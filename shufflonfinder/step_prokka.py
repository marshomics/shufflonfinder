"""Step 1: Run Prokka gene annotation on raw genome FASTAs."""

import gzip
import logging
import os
import shutil

from .sample_sheet import Sample
from .step_flanking import parse_fasta_file
from .utils import ensure_dir, run_cmd

# Prokka --compliant implies --mincontiglen 200: shorter contigs are dropped.
_PROKKA_COMPLIANT_MIN_CONTIG = 200


def map_contig_names(input_fna: str, prokka_fna: str) -> dict[str, str]:
    """Map Prokka's contig IDs back to the IDs of the input FASTA.

    Prokka --compliant renames contigs to ``gnl|Prokka|<tag>_<n>``, keeps
    their order and drops contigs shorter than 200 bp.  The mapping is
    built by position and verified by sequence length; if the two files
    cannot be reconciled an empty dict is returned (and a warning logged)
    rather than a possibly wrong mapping.
    """
    original = [
        (cid, len(seq)) for cid, seq in parse_fasta_file(input_fna).items()
        if len(seq) >= _PROKKA_COMPLIANT_MIN_CONTIG
    ]
    renamed = [(cid, len(seq)) for cid, seq in parse_fasta_file(prokka_fna).items()]
    if len(original) != len(renamed) or any(
        o_len != r_len for (_, o_len), (_, r_len) in zip(original, renamed)
    ):
        logger.warning(
            "Could not reconcile contigs of %s with Prokka output %s; "
            "original contig names will not be reported", input_fna, prokka_fna,
        )
        return {}
    return {r_id: o_id for (o_id, _), (r_id, _) in zip(original, renamed)}

logger = logging.getLogger("shufflonfinder")


def run_prokka(sample: Sample, outdir: str, cpus: int = 4) -> Sample:
    """Annotate a genome FASTA with Prokka and update the Sample paths.

    Args:
        sample: A Sample whose fna_path is set.
        outdir: Directory for Prokka output files.
        cpus: Number of threads for Prokka.

    Returns:
        The same Sample object with faa_path and gff_path populated.
    """
    ensure_dir(outdir)

    # Prokka cannot read gzip-compressed FASTA; decompress first.
    input_fna = sample.fna_path
    if input_fna.endswith(".gz"):
        input_fna = os.path.join(outdir, f"{sample.sample_id}.input.fna")
        with gzip.open(sample.fna_path, "rb") as src, open(input_fna, "wb") as dst:
            shutil.copyfileobj(src, dst)
        logger.info("Decompressed %s -> %s", sample.fna_path, input_fna)

    cmd = [
        "prokka",
        "--outdir", outdir,
        "--prefix", sample.sample_id,
        "--cpus", str(cpus),
        "--force",
        "--compliant",
        input_fna,
    ]
    run_cmd(cmd, description=f"Prokka: {sample.sample_id}")

    sample.faa_path = os.path.join(outdir, f"{sample.sample_id}.faa")
    sample.gff_path = os.path.join(outdir, f"{sample.sample_id}.gff")
    prokka_fna = os.path.join(outdir, f"{sample.sample_id}.fna")
    if os.path.isfile(prokka_fna):
        sample.contig_names = map_contig_names(input_fna, prokka_fna)
        if sample.contig_names:
            names_path = os.path.join(outdir, f"{sample.sample_id}.contig_names.tsv")
            with open(names_path, "w") as fh:
                fh.write("contig\tcontig_original\n")
                for new_id, old_id in sample.contig_names.items():
                    fh.write(f"{new_id}\t{old_id}\n")
    sample.fna_path = prokka_fna
    sample.needs_prokka = False

    # Verify outputs exist
    for attr in ("faa_path", "gff_path"):
        path = getattr(sample, attr)
        if not os.path.isfile(path):
            raise FileNotFoundError(
                f"Prokka did not produce expected output: {path}"
            )

    logger.info("Prokka complete for %s", sample.sample_id)
    return sample
