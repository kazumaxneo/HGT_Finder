"""Sliding-window GC and dinucleotide composition for the query genome."""

from Bio import SeqIO

from .io import open_text


WINDOW_SIZES = (500, 1000, 5000, 10000)
VALID_FRACTION = .9
MIN_BASELINE_WINDOWS = 40
ENCODE = bytes.maketrans(bytes(range(256)), bytes({65: 0, 67: 1, 71: 2, 84: 3}.get(i, 4) for i in range(256)))
BASE_CODES = tuple(bytes([i]) for i in range(4))
PAIR_CODES = tuple(bytes([i]) for i in range(16))


def percentile(sorted_values, probability):
    index = (len(sorted_values) - 1) * probability
    lower = int(index)
    upper = min(lower + 1, len(sorted_values) - 1)
    fraction = index - lower
    return sorted_values[lower] * (1 - fraction) + sorted_values[upper] * fraction


def signature(base_counts, pairs):
    """Relative dinucleotide frequencies pooled with their reverse complement."""
    base_total = 2 * sum(base_counts) + 4
    pair_counts = [pairs.count(code) for code in PAIR_CODES]
    pair_total = 2 * sum(pair_counts) + 16
    mono = [(base_counts[i] + base_counts[3 - i] + 1) / base_total for i in range(4)]
    return [(pair_counts[4 * i + j] + pair_counts[4 * (3 - j) + (3 - i)] + 1) / (pair_total * mono[i] * mono[j])
            for i in range(4) for j in range(4)]


def contig_composition(seq, sizes=WINDOW_SIZES):
    bases = bytes(seq).upper().translate(ENCODE)
    pairs = bytes(4 * i + j if i < 4 and j < 4 else 16 for i, j in zip(bases, bases[1:]))
    counts = [bases.count(code) for code in BASE_CODES]
    known = sum(counts)
    ref_gc = round(100 * (counts[1] + counts[2]) / known, 4) if known else None
    ref_signature = signature(counts, pairs)
    windows = {}
    for size in sizes:
        step = max(1, size // 4)
        gc_values, distances = [], []
        for start in range(0, len(bases) - size + 1, step):
            end = start + size
            frag = bases[start:end]
            local = [frag.count(code) for code in BASE_CODES]
            valid = sum(local)
            if valid < VALID_FRACTION * size:
                gc_values.append(None)
                distances.append(None)
                continue
            gc_values.append(round(100 * (local[1] + local[2]) / valid, 3))
            local_signature = signature(local, pairs[start:end - 1])
            delta = sum(abs(a - b) for a, b in zip(local_signature, ref_signature)) / 16
            distances.append(round(delta, 5))
        gcs, ds = (sorted(v for v in values if v is not None) for values in (gc_values, distances))
        band = [percentile(gcs, p) for p in (.025, .975)] if len(gcs) >= MIN_BASELINE_WINDOWS else None
        upper = percentile(ds, .95) if len(ds) >= MIN_BASELINE_WINDOWS else None
        windows[size] = dict(step=step, gc=gc_values, delta=distances, gc_band=band, delta_upper=upper)
    return dict(length=len(bases), gc=ref_gc, windows=windows)


def composition_tracks(path, scores):
    """Match query contigs by their original IDs and validate coordinate bounds."""
    max_coordinates = {}
    starts_at_origin = {}
    for row in scores:
        contig = row["contig"]
        max_coordinates[contig] = max(max_coordinates.get(contig, 0), row["end"])
        if row.get("start") == 1 and row.get("orf_id"):
            starts_at_origin.setdefault(contig, {})[row["orf_id"]] = row["end"]
    with open_text(path) as handle:
        first = next((line for line in handle if line.strip()), "")
        if not first.startswith((">", "LOCUS")):
            raise ValueError("Query DNA must be in FASTA or GenBank format")
        fmt = "fasta" if first.startswith(">") else "genbank"
        handle.seek(0)
        contigs, origin_spanning = {}, {}
        for record in SeqIO.parse(handle, fmt):
            name = record.id
            if name not in max_coordinates:
                continue
            if name in contigs:
                raise ValueError(f"Duplicate query DNA contig ID: {name}")
            if len(record.seq) < max_coordinates[name]:
                raise ValueError(f"Query DNA contig {name} is shorter than the annotated ORF coordinates")
            entry = contig_composition(record.seq)
            contigs[name] = entry
            if record.annotations.get("topology") != "circular":
                continue
            entry["circular"] = True
            candidates = starts_at_origin.get(name, {})
            for index, feature in enumerate(record.features):
                if feature.type != "CDS" or feature.location is None or len(feature.location.parts) < 2:
                    continue
                qualifiers = feature.qualifiers
                orf = qualifiers.get("locus_tag", qualifiers.get("protein_id", [f"{name}_{index}"]))[0]
                if candidates.get(orf) != len(record):
                    continue
                parts = sorted((int(part.start) + 1, int(part.end)) for part in feature.location.parts)
                if parts[0][0] == 1 and parts[-1][1] == len(record):
                    origin_spanning[orf] = parts
    if not contigs:
        raise ValueError("No contig IDs match between query DNA and the ORF coordinates")
    return dict(sizes=list(WINDOW_SIZES), contigs=contigs, origin_spanning=origin_spanning)
