"""Reciprocal protein hit filtering of the complete forward species-best cache."""

from pathlib import Path
from tempfile import TemporaryDirectory

from .gene_phylogenies import read_fasta, reverse_best_hits


def retain_reciprocal_hits(db, query_faa, reference_faa, out, *, diamond, jobs, coverage, evalue):
    forward_count = db.execute("SELECT count(*) FROM hits").fetchone()[0]
    wanted = {subject for (subject,) in db.execute("SELECT DISTINCT subject FROM hits")}
    stats = dict(forward_species_hits=forward_count, reciprocal_species_hits=0,
                 reference_proteins_searched=len(wanted), reverse_min_coverage=coverage)
    if not wanted:
        return stats
    proteins = read_fasta(reference_faa, wanted)
    if len(proteins) != len(wanted):
        missing = sorted(wanted - proteins.keys())[:3]
        raise ValueError(f"Reference FASTA is missing forward-hit proteins, including {', '.join(missing)}")
    print(f"Searching {len(proteins):,} reference proteins against the query proteome for RBHs", flush=True)
    with TemporaryDirectory(dir=out) as directory:
        reverse = reverse_best_hits(proteins, query_faa, Path(directory), out, diamond, jobs, coverage, evalue)
    with db:
        db.execute("CREATE TEMP TABLE reciprocal_matches (subject TEXT PRIMARY KEY, q TEXT) WITHOUT ROWID")
        try:
            db.executemany("INSERT INTO reciprocal_matches VALUES (?, ?)", reverse.items())
            db.execute("""DELETE FROM hits AS h WHERE NOT EXISTS (
                SELECT 1 FROM reciprocal_matches AS r WHERE r.subject=h.subject AND r.q=h.q
            )""")
        finally:
            db.execute("DROP TABLE reciprocal_matches")
    stats["reciprocal_species_hits"] = db.execute("SELECT count(*) FROM hits").fetchone()[0]
    return stats
