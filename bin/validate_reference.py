#!/usr/bin/env python3
"""Validate that a FASTA reference and GenBank annotation describe identical sequences.

Uses only the Python standard library. FASTA record IDs (the first whitespace-
delimited header token) are matched against GenBank VERSION, ACCESSION, and LOCUS.
Both record sets and their nucleotide sequences must match exactly.
"""
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path


def read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    current: str | None = None
    with path.open(encoding="utf-8") as handle:
        for line_no, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                current = line[1:].split()[0] if line[1:].split() else ""
                if not current:
                    raise ValueError(f"{path}:{line_no}: empty FASTA record identifier")
                if current in records:
                    raise ValueError(f"{path}:{line_no}: duplicate FASTA identifier {current!r}")
                records[current] = []
            else:
                if current is None:
                    raise ValueError(f"{path}:{line_no}: sequence found before first FASTA header")
                seq = re.sub(r"\\s+", "", line).upper()
                if not re.fullmatch(r"[A-Z*.-]+", seq):
                    raise ValueError(f"{path}:{line_no}: invalid characters in FASTA sequence")
                records[current].append(seq)
    if not records:
        raise ValueError(f"{path}: no FASTA records found")
    return {name: "".join(parts) for name, parts in records.items()}


def read_genbank(path: Path) -> list[dict[str, object]]:
    text = path.read_text(encoding="utf-8")
    records = []
    for record_no, chunk in enumerate(text.split("//"), 1):
        if not chunk.strip():
            continue
        locus = re.search(r"^LOCUS\\s+(\\S+)", chunk, re.MULTILINE)
        accession = re.search(r"^ACCESSION\\s+(\\S+)", chunk, re.MULTILINE)
        version = re.search(r"^VERSION\\s+(\\S+)", chunk, re.MULTILINE)
        origin = re.search(r"^ORIGIN\\s*$(.*)", chunk, re.MULTILINE | re.DOTALL)
        if not locus or not origin:
            raise ValueError(f"{path}: GenBank record {record_no} lacks LOCUS or ORIGIN")
        seq = "".join(re.findall(r"[A-Za-z]+", origin.group(1))).upper()
        if not seq:
            raise ValueError(f"{path}: GenBank record {record_no} has an empty ORIGIN sequence")
        aliases = {locus.group(1)}
        if accession:
            aliases.add(accession.group(1))
        if version:
            aliases.add(version.group(1))
        records.append({"aliases": aliases, "locus": locus.group(1), "sequence": seq})
    if not records:
        raise ValueError(f"{path}: no GenBank records found")
    return records


def validate(fasta_path: Path, genbank_path: Path) -> None:
    fasta = read_fasta(fasta_path)
    genbank = read_genbank(genbank_path)
    unmatched = []
    used: set[int] = set()

    for fasta_id, fasta_seq in fasta.items():
        candidates = [
            i for i, record in enumerate(genbank)
            if fasta_id in record["aliases"]
        ]
        if len(candidates) != 1:
            unmatched.append(fasta_id)
            continue
        idx = candidates[0]
        if idx in used:
            raise ValueError(f"FASTA identifier {fasta_id!r} maps to a GenBank record more than once")
        used.add(idx)
        gb_seq = genbank[idx]["sequence"]
        if len(fasta_seq) != len(gb_seq):
            raise ValueError(
                f"sequence length mismatch for {fasta_id!r}: FASTA={len(fasta_seq)}, "
                f"GenBank={len(gb_seq)}"
            )
        if fasta_seq != gb_seq:
            first = next(i for i, (a, b) in enumerate(zip(fasta_seq, gb_seq), 1) if a != b)
            raise ValueError(
                f"sequence mismatch for {fasta_id!r}: first differing 1-based position {first}"
            )

    if unmatched:
        raise ValueError(
            "FASTA record(s) could not be matched uniquely to GenBank VERSION/ACCESSION/LOCUS: "
            + ", ".join(unmatched)
        )
    if len(used) != len(genbank):
        extra = [str(record["locus"]) for i, record in enumerate(genbank) if i not in used]
        raise ValueError("GenBank contains record(s) absent from FASTA: " + ", ".join(extra))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", required=True, type=Path)
    parser.add_argument("--genbank", required=True, type=Path)
    args = parser.parse_args()
    try:
        validate(args.fasta, args.genbank)
    except (OSError, ValueError) as exc:
        print(f"ERROR: reference/annotation validation failed: {exc}", file=sys.stderr)
        return 1
    print(f"OK: {args.fasta} and {args.genbank} contain identical sequence records")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
