"""Build exploratory per-ORF phylogenies from a completed HGT_Finder search."""

from __future__ import annotations

import csv
import json
import os
import re
import sqlite3
import subprocess
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

from Bio import Phylo
from Bio.SeqIO.FastaIO import SimpleFastaParser

from .branch_distances import distances_from_query, read_tree
from .io import RANKS, canonical_accession, dump_json, open_text, tsv_write
from .search import execute


def read_fasta(path, wanted=None):
    sequences = {}
    with open_text(path) as handle:
        for header, seq in SimpleFastaParser(handle):
            name = header.split()[0]
            if wanted is None or name in wanted:
                if name in sequences:
                    raise ValueError(f"{path}: duplicate FASTA ID {name}")
                sequences[name] = seq
    return sequences


def write_fasta(path, records):
    with path.open("w", encoding="utf-8") as handle:
        for name, seq in records:
            handle.write(f">{name}\n{seq}\n")


def select_refs(rows, query_genus, distance, limit):
    near = sorted((row for row in rows if row["tax"].get("genus") == query_genus),
                  key=lambda row: (distance[row["tip"]], -row["bits"], row["tip"]))
    far = sorted((row for row in rows if row["tax"].get("genus") != query_genus),
                 key=lambda row: (-row["bits"], row["tip"]))
    first_per_genus = {}
    for row in far:
        first_per_genus.setdefault(row["tax"].get("genus"), row)
    diverse = list(first_per_genus.values())
    primary = near[:limit // 2] + far[:limit // 4] + diverse
    distinct = {row["tip"]: row for row in primary + far + near}
    return list(distinct.values())[:limit]


def candidate_hits(db_path, orfs, tip_by_genome, query_tip, query_genus, distance, coverage, pool, *, coverage_by_orf=None):
    with closing(sqlite3.connect(db_path.resolve().as_uri() + "?mode=ro", uri=True)) as db:
        required = {"hits": {"q", "genome", "subject", "bits", "qcov", "scov"},
                    "reference_taxonomy": {"genome", "accession", "taxonomy"}}
        schema = {table: {col[1] for col in db.execute(f"PRAGMA table_info({table})")} for table in required}
        for table, columns in required.items():
            if not columns <= schema[table]:
                raise ValueError(f"{db_path}: {table} must contain {', '.join(sorted(columns))}")
        identity_column = "pident" if "pident" in schema["hits"] else "NULL"
        taxa = {number: (tip_by_genome.get(canonical_accession(accession)), json.loads(tax))
                for number, accession, tax in db.execute("SELECT genome,accession,taxonomy FROM reference_taxonomy")}
        if not any(tip and tip != query_tip for tip, _ in taxa.values()):
            raise ValueError("The host tree has no matching reference genome IDs in the saved run")
        candidates = {}
        for orf in orfs:
            rows = []
            minimum = (coverage_by_orf or {}).get(orf, coverage)
            hits = db.execute(f"SELECT genome,subject,bits,{identity_column} FROM hits WHERE q=? AND qcov>=? AND scov>=?",
                              (orf, minimum, minimum))
            for genome, subject, bits, pident in hits:
                tip, tax = taxa[genome]
                if tip and tip != query_tip:
                    rows.append(dict(tip=tip, subject=subject, bits=bits, pident=pident, tax=tax))
            candidates[orf] = select_refs(rows, query_genus, distance, pool)
    return candidates


def reverse_best_hits(proteins, query_faa, scratch, out, diamond, jobs, coverage, evalue):
    source = scratch / "reference.faa"
    result = scratch / "reverse.tsv"
    database = scratch / "query"
    write_fasta(source, proteins.items())
    log = out / "reverse_search.log"
    execute([diamond, "makedb", "--in", str(query_faa), "--db", str(database), "--threads", str(jobs)], log)
    execute([diamond, "blastp", "--query", str(source), "--db", str(database), "--out", str(result),
             "--threads", str(jobs), "--evalue", str(evalue), "--very-sensitive", "--max-target-seqs", "0",
             "--outfmt", "6", "qseqid", "sseqid", "bitscore", "qstart", "qend", "sstart", "send", "qlen", "slen"], log)
    best = {}
    with result.open(encoding="utf-8", newline="") as handle:
        for subject, orf, score, qstart, qend, sstart, send, qlen, slen in csv.reader(handle, delimiter="\t"):
            bits = float(score)
            covers = (abs(int(qend) - int(qstart)) + 1 >= coverage * int(qlen)
                      and abs(int(send) - int(sstart)) + 1 >= coverage * int(slen))
            previous = best.get(subject)
            if previous is None or bits > previous[0]:
                best[subject] = (bits, orf, covers)
            elif bits == previous[0] and orf != previous[1]:
                best[subject] = (bits, None, False)
            elif bits == previous[0] and covers:
                best[subject] = (bits, orf, True)
    return {subject: orf for subject, (_, orf, covers) in best.items() if covers}


def infer_gene_phylogenies(run_dir, query_faa, reference_faa, host_path, out, labels, *, query_tip=None,
                           jobs=4, max_refs=48, coverage=None, diamond="diamond", mafft="mafft", fasttree="FastTree"):
    db_path = run_dir / "species_hits.sqlite"
    if not db_path.is_file():
        raise ValueError(f"No species hit data at {db_path}")
    manifest = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    rbh = manifest.get("rbh", {})
    fallback = rbh.get("coverage_fallback", {})
    fallback_orfs = set(fallback.get("orf_ids", ()))
    coverage_by_orf = {orf: fallback["min_coverage"] for orf in fallback_orfs} if coverage is None else {}
    coverage = .8 if coverage is None else coverage
    query_tax = manifest["query_taxonomy"]
    if not query_tip:
        query_tip = manifest.get("query_genome")
    if not query_tip:
        raise ValueError("Specify the query genome's host-tree tip with --query-tip")
    host, host_tips = read_tree(host_path)
    safe_tips = [tip for tip in host_tips if re.fullmatch(r"[A-Za-z0-9_.-]+", tip)]
    tip_by_genome = {}
    for tip in safe_tips:
        code = canonical_accession(tip)
        if code in tip_by_genome:
            raise ValueError(f"Host tree has duplicate genome accession {code}")
        tip_by_genome[code] = tip
    query_tip = tip_by_genome.get(canonical_accession(query_tip))
    if not query_tip:
        raise ValueError("Query tip must be a named host-tree leaf using letters, numbers, '.', '_' or '-'")
    distance = distances_from_query(host, host_tips, query_tip)
    query_genus = query_tax.get("genus", "")
    query = read_fasta(query_faa)
    if not any(orf in query for orf in labels):
        raise ValueError("No query FASTA IDs match the ORF IDs from the run")
    candidates = candidate_hits(db_path, (orf for orf in labels if orf in query), tip_by_genome,
                                query_tip, query_genus, distance, coverage, 3 * max_refs,
                                coverage_by_orf=coverage_by_orf)
    wanted = {hit["subject"] for rows in candidates.values() for hit in rows}
    proteins = read_fasta(reference_faa, wanted) if wanted else {}
    if wanted and not proteins:
        raise ValueError("Reference FASTA IDs do not match the search. Use the encoded proteins.faa from build-db")
    trees = out / "trees"
    trees.mkdir(parents=True)
    print(f"Preparing {len(labels):,} gene trees using up to {max_refs} references per gene", flush=True)
    with TemporaryDirectory(dir=out) as tmp:
        scratch = Path(tmp)
        same_fastas = (rbh.get("query_faa") and rbh.get("reference_faa")
                       and Path(rbh["query_faa"]).resolve() == query_faa.resolve()
                       and Path(rbh["reference_faa"]).resolve() == reference_faa.resolve())
        cached = set()
        reverse = {}
        verify = {}
        for orf, rows in candidates.items():
            required = coverage_by_orf.get(orf, coverage)
            retained_coverage = fallback["min_coverage"] if orf in fallback_orfs else rbh.get("reverse_min_coverage", -1)
            if same_fastas and retained_coverage >= required:
                cached.add(orf)
                continue
            subjects = verify.setdefault(required, set())
            subjects.update(row["subject"] for row in rows if row["subject"] in proteins)
        if cached:
            print("Using reciprocal best hits from the scoring run", flush=True)
        for required, subjects in sorted(verify.items()):
            if not subjects:
                continue
            with TemporaryDirectory(dir=scratch) as search_dir:
                reverse[required] = reverse_best_hits({sid: proteins[sid] for sid in subjects},
                                                       query_faa, Path(search_dir), out, diamond, jobs, required,
                                                       manifest["parameters"]["evalue"])
            print(f"Reverse search at {required:.0%} coverage retained {len(reverse[required]):,} reference proteins", flush=True)

        def build(orf):
            rows = candidates.get(orf, [])
            confirmed = reverse.get(coverage_by_orf.get(orf, coverage), {})
            matches = [row for row in rows if orf in cached or confirmed.get(row["subject"]) == orf]
            missing_fasta = sum(row["subject"] not in proteins for row in rows)
            refs = select_refs([row for row in matches if row["subject"] in proteins], query_genus, distance, max_refs)
            status = dict(orf_id=orf, gene=labels[orf].get("gene", ""), candidate_refs=len(rows),
                          missing_reference_sequences=missing_fasta, retained_refs=len(refs), blastp_refs=0, plot_type="")
            folder = trees / orf
            if folder.parent != trees or folder == trees or orf in (".", ".."):
                raise ValueError(f"ORF ID is not usable as a directory name: {orf}")

            def save_tips(plot_refs):
                folder.mkdir(exist_ok=True)
                tips = [dict(tip_id=query_tip, gtdb_taxonomy=_lineage_text(query_tax), role="query", bitscore="", pident="")]
                tips += [dict(tip_id=r["tip"], gtdb_taxonomy=_lineage_text(r["tax"]), role="",
                              bitscore=r["bits"], pident=r["pident"]) for r in plot_refs]
                tsv_write(folder / "tips.tsv", tips)
                status["blastp_refs"] = sum(r["pident"] is not None for r in plot_refs)

            def save_blastp():
                plot_refs = [row for row in matches if row["pident"] is not None]
                if orf in query:
                    save_tips(select_refs(plot_refs, query_genus, distance, max_refs))
                    status["plot_type"] = "blastp" if plot_refs else "query_only"

            if orf not in query or len(refs) < 2:
                status["status"] = "no_query_sequence" if orf not in query else "insufficient_references"
                save_blastp()
                return status
            with TemporaryDirectory(dir=scratch) as work_dir:
                work = Path(work_dir)
                input_faa = work / "input.faa"
                aligned = work / "alignment.faa"
                gene_tree = work / "gene.nwk"
                write_fasta(input_faa, [(query_tip, query[orf])] + [(r["tip"], proteins[r["subject"]]) for r in refs])
                log = work / "tree.log"
                with log.open("w", encoding="utf-8") as messages:
                    for command, output in [([mafft, "--quiet", "--retree", "1", "--maxiterate", "0", "--thread", "1", str(input_faa)], aligned),
                                            ([fasttree, "-quiet", "-nosupport", str(aligned)], gene_tree)]:
                        with output.open("w", encoding="utf-8") as handle:
                            result = subprocess.run(command, stdout=handle, stderr=messages, check=False,
                                                    env={**os.environ, "OMP_NUM_THREADS": "1"})
                        if result.returncode != 0:
                            break
                try:
                    if result.returncode != 0 or set(read_tree(gene_tree)[1]) != {query_tip, *(r["tip"] for r in refs)}:
                        raise ValueError("Tree command failed or omitted reference tips")
                except (ValueError, OSError, Phylo.NewickIO.NewickError):
                    folder.mkdir()
                    log.replace(folder / "tree.log")
                    status["status"] = "tree_failed"
                    save_blastp()
                    return status
                folder.mkdir()
                gene_tree.replace(folder / "gene.nwk")
            save_tips(refs)
            status["status"] = "plotted"
            status["plot_type"] = "gene_tree"
            return status

        with ThreadPoolExecutor(max_workers=jobs) as workers:
            statuses = []
            for count, status in enumerate(workers.map(build, labels), start=1):
                statuses.append(status)
                if count % 250 == 0:
                    print(f"Processed {count:,}/{len(labels):,} ORFs", flush=True)
    tsv_write(out / "orf_status.tsv", statuses)
    built = [row["orf_id"] for row in statuses if row["status"] == "plotted"]
    plotted = [row["orf_id"] for row in statuses if row["plot_type"]]
    dump_json(out / "phylogeny_run.json", dict(query_tip=query_tip, input_orfs=len(labels), built_orfs=len(built),
                                              plotted_orfs=len(plotted), min_tree_refs=2,
                                              fallback_coverage=fallback.get("min_coverage") if coverage_by_orf else None,
                                              max_refs=max_refs, coverage=coverage, evalue=manifest["parameters"]["evalue"],
                                              host_tree=str(host_path.resolve()), reference_fasta=str(reference_faa.resolve()),
                                              query_fasta=str(query_faa.resolve()), run_dir=str(run_dir.resolve())))
    return trees, plotted


def _lineage_text(tax):
    return ";".join(tax.get(rank) or f"{prefix}__" for rank, prefix in zip(RANKS, "dpcofgs"))
