"""Map independent mobile-element predictions to query CDS coordinates."""

from collections import Counter, defaultdict
import csv
from dataclasses import asdict, dataclass
from pathlib import Path
import subprocess
from urllib.parse import unquote

from Bio import SeqIO

from .io import digest, dump_json, open_text, tsv_write


@dataclass(frozen=True)
class Region:
    contig: str
    start: int
    end: int
    source: str
    kind: str
    name: str


ME_TYPES = {
    "insertion_sequence": "IS", "is_common_region": "ISCR",
    "unit_transposon": "Transposon", "composite_transposon": "Composite transposon",
    "rt": "Retrotransposon", "mite": "MITE", "mobile_insertion_cassette": "Mobile insertion cassette",
}
PHAGE_KINDS = {"Prophage region", "Viral contig", "Viral hallmark"}


def read_gff(path, source, types):
    with open_text(path) as handle:
        for line in handle:
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            contig, _, feature, start, end, _, _, _, attributes = line.rstrip("\n").split("\t")
            if feature in types:
                attrs = dict(item.split("=", 1) for item in attributes.split(";") if "=" in item)
                name = attrs.get("family") or attrs.get("Name") or attrs.get("ID") or ""
                seq_id = unquote(contig).split(maxsplit=1)[0]
                yield Region(seq_id, int(start), int(end), source, types[feature], unquote(name))


def checked_tsv(path, required):
    with open_text(path) as handle:
        rows = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(rows.fieldnames or ()):
            raise ValueError(f"{path}: missing expected geNomad columns {sorted(required)}")
        yield from rows


def genomad_regions(folder, lengths):
    summary = folder / "query_summary/query_virus_summary.tsv"
    for row in checked_tsv(summary, {"seq_name", "coordinates", "topology"}):
        name = row["seq_name"]
        if row["topology"] == "Provirus":
            contig = name.rsplit("|provirus_", 1)[0]
            start, end = map(int, row["coordinates"].split("-"))
            yield Region(contig, start, end, "geNomad", "Prophage region", name)
        else:
            yield Region(name, 1, lengths[name], "geNomad", "Viral contig", name)
    markers = folder / "query_annotate/query_genes.tsv"
    columns = {"gene", "start", "end", "virus_hallmark", "annotation_description", "marker"}
    for row in checked_tsv(markers, columns):
        if row["virus_hallmark"] == "1":
            name = row["annotation_description"]
            if name in ("", "NA"):
                name = row["marker"]
            yield Region(row["gene"].rsplit("_", 1)[0], int(row["start"]), int(row["end"]),
                         "geNomad", "Viral hallmark", name)


def query_coordinates(source, fasta):
    lengths, parts = {}, {}
    with open_text(source) as handle, fasta.open("w", encoding="utf-8") as output:
        first = next((line for line in handle if line.strip()), "")
        if not first.startswith((">", "LOCUS")):
            raise ValueError("Mobile-element annotation requires query FASTA or GenBank DNA")
        handle.seek(0)
        for record in SeqIO.parse(handle, "fasta" if first.startswith(">") else "genbank"):
            contig = record.id
            if contig in lengths:
                raise ValueError(f"Duplicate query DNA contig ID: {contig}")
            lengths[contig] = len(record)
            record.description = ""
            SeqIO.write(record, output, "fasta")
            for index, feature in enumerate(record.features):
                if feature.type == "CDS" and feature.location and len(feature.location.parts) > 1:
                    q = feature.qualifiers
                    orf = q.get("locus_tag", q.get("protein_id", [f"{contig}_{index}"]))[0]
                    parts[contig, orf] = [(int(part.start) + 1, int(part.end)) for part in feature.location.parts]
    if not lengths:
        raise ValueError("The input contains no DNA sequences")
    return lengths, parts


def run_tools(fasta, raw, threads, isescan, mefinder, genomad, genomad_db):
    raw.mkdir()
    commands = {
        "isescan": [isescan, "--seqfile", fasta, "--output", raw / "isescan", "--nthread", str(threads)],
        "mefinder": [mefinder, "find", "--gff", "--contig", fasta, "--threads", str(threads),
                     "--temp-dir", raw / "mefinder_tmp", raw / "mefinder"],
        "genomad": [genomad, "end-to-end", "--cleanup", "--threads", str(threads), fasta,
                    raw / "genomad", genomad_db.resolve()],
    }
    for name, command in commands.items():
        with (raw / f"{name}.log").open("w", encoding="utf-8") as handle:
            subprocess.run(command, stdout=handle, stderr=subprocess.STDOUT, check=True)
    return {key: list(map(str, command)) for key, command in commands.items()}


def annotate_mobile(source, genes, out, *, threads=4, isescan="isescan.py", mefinder="mefinder",
                    genomad="genomad", genomad_db=None, tool_results=None):
    """Run the tools or import their completed results, then annotate each CDS."""
    if threads < 1 or (tool_results is None and genomad_db is None):
        raise ValueError("Provide --genomad-db (or --mobile-tool-results) and a positive thread count")
    out = out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    fasta = out / "query.fna"
    lengths, parts = query_coordinates(source, fasta)
    raw = tool_results.resolve() if tool_results else out / "raw"
    commands = run_tools(fasta, raw, threads, isescan, mefinder, genomad, genomad_db) if tool_results is None else {}
    is_files = sorted(file for file in (raw / "isescan").rglob("*.gff")
                      if file.relative_to(raw / "isescan").parts[0] not in {"proteome", "hmm"})
    if not is_files:
        log = raw / "isescan.log"
        no_hits = ("No IS element was found", "No results returned by HMM search was found")
        if not log.is_file() or not any(text in log.read_text(errors="replace") for text in no_hits):
            raise ValueError("ISEScan results are missing (no result GFF or successful zero-hit message)")
    predictions = [region for file in is_files for region in read_gff(file, "ISEScan", {"insertion_sequence": "IS"})]
    predictions.extend(read_gff(raw / "mefinder.gff", "MobileElementFinder", ME_TYPES))
    predictions.extend(genomad_regions(raw / "genomad", lengths))
    predictions = sorted(set(predictions), key=lambda r: (r.contig, r.start, r.end, r.kind, r.source, r.name))
    by_contig = defaultdict(list)
    for region in predictions:
        if region.contig not in lengths or not 1 <= region.start <= region.end <= lengths[region.contig]:
            raise ValueError(f"Invalid mobile-element coordinates: {region}")
        by_contig[region.contig].append(region)
    annotations, overlaps = {}, []
    for gene in genes:
        orf, contig = gene["orf_id"], gene["contig"]
        if contig not in lengths or gene["end"] > lengths[contig]:
            raise ValueError(f"Query DNA coordinates do not match ORF {orf}")
        intervals = parts.get((contig, orf), [(gene["start"], gene["end"])])
        coding_length = sum(end - start + 1 for start, end in intervals)
        mobile, phage = set(), set()
        for region in by_contig[contig]:
            if region.start > gene["end"]:
                break
            length = sum(max(0, min(end, region.end) - max(start, region.start) + 1)
                         for start, end in intervals)
            if length * 2 < coding_length:
                continue
            overlaps.append(dict(orf_id=orf, **asdict(region), overlap_bp=length, fraction_cds=length / coding_length))
            label = f"{region.kind} ({region.name})" if region.name and region.kind not in (
                "Prophage region", "Viral contig") else region.kind
            (phage if region.kind in PHAGE_KINDS else mobile).add(label)
        if not mobile and "transposase" in gene.get("product", "").lower():
            mobile.add("Transposase (input annotation)")
        annotations[orf] = dict(is_transposon="; ".join(sorted(mobile)), phage="; ".join(sorted(phage)))
    region_columns = list(Region.__dataclass_fields__)
    tsv_write(out / "mobile_regions.tsv", [asdict(r) for r in predictions], region_columns)
    tsv_write(out / "mobile_overlaps.tsv", overlaps, ["orf_id", *region_columns, "overlap_bp", "fraction_cds"])
    tsv_write(out / "orf_mobile_annotations.tsv", [dict(orf_id=orf, **row) for orf, row in annotations.items()])
    manifest = dict(
        tools=["ISEScan", "MobileElementFinder", "geNomad"], source_mode="saved" if tool_results else "executed",
        commands=commands, query_sha256=digest(source), minimum_cds_overlap=0.5,
        regions_tsv="mobile_regions.tsv", overlaps_tsv="mobile_overlaps.tsv", orfs_tsv="orf_mobile_annotations.tsv",
        region_counts=dict(Counter(region.kind for region in predictions)),
        genes_with_is_transposon=sum(bool(row["is_transposon"]) for row in annotations.values()),
        genes_with_phage_evidence=sum(bool(row["phage"]) for row in annotations.values()),
    )
    dump_json(out / "mobile_run.json", manifest)
    return annotations, manifest
