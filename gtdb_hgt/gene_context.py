"""Per-gene sequence and neighbourhood context for reviewing HGT candidates.

The genome view already plots sliding-window GC and dinucleotide deviation. These values describe each CDS
itself: GC and GC3 relative to all CDS in the query, codon adaptation to ribosomal protein genes, and distances
to tRNA genes and mobile-element genes. They are review aids and do not change the HGT call.
"""

import math
import re
from collections import Counter

from Bio import SeqIO
from Bio.Data.CodonTable import unambiguous_dna_by_id

from .io import open_text

GENETIC_CODE = 11
MIN_REFERENCE_GENES = 10
RIBOSOMAL = re.compile(r"\b(?:[35]0S\s+)?ribosomal\s+(?:sub(?:unit)?\s+)?protein\s+[LS]\d", re.I)
NOT_RIBOSOMAL = re.compile(r"methyl|acetyl|modif|maturation|assembly|synthase|kinase|-like|biogenesis|binding", re.I)
RNA_FEATURES = ("tRNA", "tmRNA")
CONTEXT_FIELDS = ("gene_gc", "gene_gc3", "gc_delta", "gc3_delta", "cai", "trna_distance_bp", "mobile_distance_bp")


def synonymous_families(code=GENETIC_CODE):
    families = {}
    for codon, aa in unambiguous_dna_by_id[code].forward_table.items():
        families.setdefault(aa, []).append(codon)
    return {aa: codons for aa, codons in families.items() if len(codons) > 1}


def codons(seq):
    return [seq[i:i + 3] for i in range(0, len(seq) - len(seq) % 3, 3)]


def is_ribosomal_protein(product):
    return bool(RIBOSOMAL.search(product or "")) and not NOT_RIBOSOMAL.search(product or "")


def cai_weights(reference_sequences, code=GENETIC_CODE):
    """Relative adaptiveness of each codon (Sharp & Li 1987) from the reference genes; 0.5 pseudocounts."""
    counts = Counter(c for seq in reference_sequences for c in codons(seq))
    weights = {}
    for family in synonymous_families(code).values():
        best = max(counts[c] for c in family) + .5
        weights.update({c: (counts[c] + .5) / best for c in family})
    return weights


def cai(seq, weights):
    values = [math.log(weights[c]) for c in codons(seq)[1:] if c in weights]
    return math.exp(sum(values) / len(values)) if values else None


def gc_counts(seq):
    gc = seq.count("G") + seq.count("C")
    acgt = gc + seq.count("A") + seq.count("T")
    third = seq[2::3][:len(seq) // 3]
    gc3 = third.count("G") + third.count("C")
    acgt3 = gc3 + third.count("A") + third.count("T")
    return gc, acgt, gc3, acgt3


def percent(part, whole):
    return 100 * part / whole if whole else None


def read_query_dna(path):
    with open_text(path) as handle:
        first = next((line for line in handle if line.strip()), "")
        fmt = "fasta" if first.startswith(">") else "genbank"
        handle.seek(0)
        return list(SeqIO.parse(handle, fmt))


def interval_gap(a_start, a_end, b_start, b_end, length=None):
    """Bases between two 1-based closed intervals; 0 when they overlap. Wraps on circular contigs."""
    gap = max(0, max(a_start, b_start) - min(a_end, b_end) - 1)
    if length:
        gap = min(gap, max(0, length - max(a_end, b_end) + min(a_start, b_start) - 1))
    return gap


def nearest(intervals, start, end, length=None):
    distances = [interval_gap(start, end, s, e, length) for s, e in intervals]
    return min(distances) if distances else None


def nearest_spans(intervals, own, length=None):
    distances = [d for s, e in own if (d := nearest(intervals, s, e, length)) is not None]
    return min(distances) if distances else None


def is_mobile(row):
    return any((row.get(key) or "-") not in ("", "-") for key in ("is_transposon", "phage"))


def gene_context(path, genes):
    """Return per-ORF context values and a summary of the reference sets used."""
    records = read_query_dna(path)
    by_contig = {record.id: record for record in records}
    cds = {}
    parts = {}
    trnas = {}
    has_features = False
    for record in records:
        for index, feature in enumerate(record.features):
            if feature.type in RNA_FEATURES:
                has_features = True
                trnas.setdefault(record.id, []).append((int(feature.location.start) + 1, int(feature.location.end)))
            elif feature.type == "CDS":
                has_features = True
                q = feature.qualifiers
                orf = q.get("locus_tag", q.get("protein_id", [f"{record.id}_{index}"]))[0]
                cds[orf] = str(feature.extract(record.seq)).upper()
                parts[orf] = [(int(p.start) + 1, int(p.end)) for p in feature.location.parts]
    sequences = {}
    for row in genes:
        orf, record = row["orf_id"], by_contig.get(row["contig"])
        if orf in cds:
            sequences[orf] = cds[orf]
        elif record is not None:
            start, end = int(row["start"]), int(row["end"])
            seq = record.seq[start - 1:end]
            sequences[orf] = str(seq.reverse_complement() if str(row.get("strand")) in ("-1", "-") else seq).upper()
    totals = [0, 0, 0, 0]
    for seq in sequences.values():
        totals = [a + b for a, b in zip(totals, gc_counts(seq))]
    genome_gc, genome_gc3 = percent(totals[0], totals[1]), percent(totals[2], totals[3])
    reference = [sequences[row["orf_id"]] for row in genes
                 if row["orf_id"] in sequences and is_ribosomal_protein(row.get("product"))]
    weights = cai_weights(reference) if len(reference) >= MIN_REFERENCE_GENES else None
    def spans(row):
        return parts.get(row["orf_id"]) or [(int(row["start"]), int(row["end"]))]

    mobile = {}
    for row in genes:
        if is_mobile(row):
            mobile.setdefault(row["contig"], []).extend(spans(row))
    any_mobile = any("is_transposon" in row or "phage" in row for row in genes)
    values = {}
    for row in genes:
        orf, seq = row["orf_id"], sequences.get(row["orf_id"])
        record = by_contig.get(row["contig"])
        length = len(record) if record is not None and record.annotations.get("topology") == "circular" else None
        own = spans(row)
        entry = dict.fromkeys(CONTEXT_FIELDS)
        if seq:
            gc, acgt, gc3, acgt3 = gc_counts(seq)
            entry["gene_gc"] = percent(gc, acgt)
            entry["gene_gc3"] = percent(gc3, acgt3) if len(seq) % 3 == 0 else None
            if entry["gene_gc"] is not None and genome_gc is not None:
                entry["gc_delta"] = entry["gene_gc"] - genome_gc
            if entry["gene_gc3"] is not None and genome_gc3 is not None:
                entry["gc3_delta"] = entry["gene_gc3"] - genome_gc3
            if weights and len(seq) % 3 == 0:
                entry["cai"] = cai(seq, weights)
        if has_features:
            entry["trna_distance_bp"] = nearest_spans(trnas.get(row["contig"], ()), own, length)
        if any_mobile:
            entry["mobile_distance_bp"] = 0 if is_mobile(row) else nearest_spans(mobile.get(row["contig"], ()), own, length)
        values[orf] = entry
    summary = dict(genome_cds_gc=genome_gc, genome_cds_gc3=genome_gc3, cai_reference_genes=len(reference),
                   cai_reference="ribosomal proteins" if weights else None, genetic_code=GENETIC_CODE,
                   trna_genes=sum(map(len, trnas.values())) if has_features else None)
    return values, summary


def hgt_neighbours(genes, calls, flank=5):
    """Number of other HGT calls among the `flank` genes on each side, ordered along each contig."""
    by_contig = {}
    for row in genes:
        by_contig.setdefault(row["contig"], []).append(row)
    counts = {}
    for rows in by_contig.values():
        rows.sort(key=lambda r: (int(r["start"]), int(r["end"])))
        flags = [calls.get(r["orf_id"]) == "hgt_candidate" for r in rows]
        for i, row in enumerate(rows):
            window = flags[max(0, i - flank):i] + flags[i + 1:i + 1 + flank]
            counts[row["orf_id"]] = sum(window)
    return counts
