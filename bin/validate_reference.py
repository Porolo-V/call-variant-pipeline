#!/usr/bin/env python3
"""Check that a FASTA reference and GenBank annotation describe identical sequences."""

import re
import sys
from pathlib import Path


def read_fasta(path):
    records = {}
    name = None
    chunks = []
    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    if name in records:
                        raise ValueError(f"duplicate FASTA identifier: {name}")
                    records[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                if not name:
                    raise ValueError(f"empty FASTA identifier at line {line_number}")
                chunks = []
            else:
                if name is None:
                    raise ValueError(f"sequence found before FASTA header at line {line_number}")
                chunks.append(re.sub(r"\\s+", "", line))
    if name is not None:
        if name in records:
            raise ValueError(f"duplicate FASTA identifier: {name}")
        records[name] = "".join(chunks).upper()
    if not records:
        raise ValueError("FASTA contains no records")
    for identifier, sequence in records.items():
        if not sequence:
            raise ValueError(f"FASTA record {identifier} has no sequence")
        if not re.fullmatch(r"[A-Z.*-]+", sequence):
            raise ValueError(f"FASTA record {identifier} contains unexpected sequence characters")
    return records


def read_genbank(path):
    records = []
    current = None
    in_origin = False
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("LOCUS"):
                if current is not None:
                    raise ValueError("new LOCUS encountered before previous GenBank record ended with //")
                fields = line.split()
                if len(fields) < 2:
                    raise ValueError("malformed GenBank LOCUS line")
                current = {"locus": fields[1], "accessions": [], "version": None, "sequence": []}
                in_origin = False
            elif current is not None and line.startswith("ACCESSION"):
                current["accessions"].extend(line.split()[1:])
            elif current is not None and line.startswith("VERSION"):
                fields = line.split()
                if len(fields) > 1:
                    current["version"] = fields[1]
            elif current is not None and line.startswith("ORIGIN"):
                in_origin = True
            elif current is not None and line.strip() == "//":
                if not in_origin:
                    raise ValueError(f"GenBank record {current['locus']} has no ORIGIN section")
                current["sequence"] = "".join(current["sequence"]).upper()
                records.append(current)
                current = None
                in_origin = False
            elif current is not None and in_origin:
                current["sequence"].append(re.sub(r"[^A-Za-z]", "", line))
    if current is not None:
        raise ValueError(f"GenBank record {current['locus']} is not terminated by //")
    if not records:
        raise ValueError("GenBank file contains no records")
    return records


def main():
    if len(sys.argv) != 3:
        raise ValueError("usage: validate_reference.py <reference.fasta> <annotation.gbk>")

    fasta_path, gbk_path = map(Path, sys.argv[1:])
    fasta = read_fasta(fasta_path)
    genbank = read_genbank(gbk_path)

    aliases = {}
    for record in genbank:
        if not record["sequence"]:
            raise ValueError(f"GenBank record {record['locus']} has no sequence")
        names = {record["locus"], *record["accessions"]}
        if record["version"]:
            names.add(record["version"])
        for name in names:
            aliases.setdefault(name, []).append(record)

    matched = set()
    problems = []
    for fasta_id, fasta_sequence in fasta.items():
        candidates = aliases.get(fasta_id, [])
        if len(candidates) != 1:
            problems.append(
                f"FASTA record '{fasta_id}' matches {len(candidates)} GenBank records "
                "(expected exactly one; identifiers must share LOCUS, ACCESSION or VERSION)"
            )
            continue
        record = candidates[0]
        key = id(record)
        if key in matched:
            problems.append(f"multiple FASTA records resolve to GenBank record '{record['locus']}'")
            continue
        matched.add(key)
        gbk_sequence = record["sequence"]
        if len(fasta_sequence) != len(gbk_sequence):
            problems.append(
                f"sequence length differs for '{fasta_id}': FASTA={len(fasta_sequence)}, "
                f"GenBank={len(gbk_sequence)}"
            )
        elif fasta_sequence != gbk_sequence:
            problems.append(f"sequence content differs for '{fasta_id}' (same length, different bases)")

    unmatched = [r["locus"] for r in genbank if id(r) not in matched]
    if unmatched:
        problems.append("GenBank record(s) absent from FASTA: " + ", ".join(unmatched))

    if problems:
        raise ValueError(
            "Reference FASTA and GenBank annotation do not describe the same sequences:\\n  - "
            + "\\n  - ".join(problems)
        )

    print(
        f"Reference validation passed: {len(fasta)} sequence(s); "
        "FASTA and GenBank sequences match exactly."
    )


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        sys.exit(1)
