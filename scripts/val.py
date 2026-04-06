# val.py - tool availability checks and input file validation

import argparse
import logging
import shutil
import subprocess
from pathlib import Path


def check_tool(name: str) -> str:
    """Return full path of name on PATH, or raise RuntimeError if not found."""
    path = shutil.which(name)
    if path is None:
        raise RuntimeError(f"'{name}' not found on PATH - install samtools >= 1.17")
    return path


def validate_inputs(args: argparse.Namespace, log: logging.Logger) -> None:
    """Check that all input files exist and generate .fai if missing."""
    cram = Path(args.cram)
    ref  = Path(args.reference)

    if not cram.exists():
        raise FileNotFoundError(f"CRAM not found: {cram}")
    if cram.suffix.lower() != ".cram":
        log.warning("file does not have .cram extension: %s", cram)

    # accept either sample.cram.crai or sample.crai
    crai_a = cram.with_suffix(".cram.crai")
    crai_b = Path(str(cram) + ".crai")
    if not crai_a.exists() and not crai_b.exists():
        raise FileNotFoundError(
            f"CRAM index not found - run: samtools index {cram}"
        )

    if not ref.exists():
        raise FileNotFoundError(f"reference FASTA not found: {ref}")

    fai = Path(str(ref) + ".fai")
    if not fai.exists():
        log.info("generating .fai index")
        result = subprocess.run(["samtools", "faidx", str(ref)],
                                stderr=subprocess.PIPE, text=True)
        if result.returncode != 0:
            raise RuntimeError(f"samtools faidx failed: {result.stderr.strip()}")
        log.info(".fai created")

    # if args.min_mapq < 0 or args.min_mapq > 255:
    #     raise ValueError(f"--min-mapq must be in [0, 255], got {args.min_mapq}")
    # if args.min_baseq < 0 or args.min_baseq > 93:
    #     raise ValueError(f"--min-baseq must be in [0, 93], got {args.min_baseq}")
    # if args.threads < 1:
    #     raise ValueError(f"--threads must be >= 1, got {args.threads}")