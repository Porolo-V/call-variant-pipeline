#!/usr/bin/env python3
"""Compare a normalized VCF with a tab-separated variant truth set.

Truth columns: sample, chrom, pos, ref, alt, genotype.
The ALT column may contain comma-separated alleles; genotype allele indexes
refer to that ALT list (VCF convention: 0=REF, 1=first ALT, ...).

VCF and truth variants must already use the same reference and normalized
representation (for example, run bcftools norm -f REF -c e -m -any first).
"""
import argparse
import gzip
import json
import math
import sys
from collections import defaultdict
from pathlib import Path


def open_text(path):
    path = str(path)
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def variant_type(ref, alt):
    if len(ref) == 1 and len(alt) == 1:
        return "SNP"
    if len(ref) != len(alt):
        return "INDEL"
    return "OTHER"


def parse_gt(value, context):
    if value in ("", ".", "./.", ".|."):
        return None
    sep = "/" if "/" in value else "|" if "|" in value else None
    alleles = value.split(sep) if sep else [value]
    try:
        parsed = [int(a) if a != "." else None for a in alleles]
    except ValueError as exc:
        raise ValueError(f"{context}: invalid GT {value!r}") from exc
    if any(a is not None and a < 0 for a in parsed):
        raise ValueError(f"{context}: negative allele index in GT {value!r}")
    return parsed


def dosage(gt, allele_index):
    if gt is None or any(a is None for a in gt):
        return None
    return sum(a == allele_index for a in gt)


def load_truth(path):
    truth = defaultdict(dict)
    with open_text(path) as handle:
        header = None
        for line_no, line in enumerate(handle, 1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if header is None:
                header = fields
                required = ["sample", "chrom", "pos", "ref", "alt", "genotype"]
                if header != required:
                    raise ValueError(f"{path}:{line_no}: expected header {required}")
                continue
            if len(fields) != 6:
                raise ValueError(f"{path}:{line_no}: expected 6 tab-separated columns")
            sample, chrom, pos_text, ref, alt_text, gt_text = fields
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise ValueError(f"{path}:{line_no}: invalid position {pos_text!r}") from exc
            alts = alt_text.split(",")
            gt = parse_gt(gt_text, f"{path}:{line_no}")
            if not alts or any(not a or a == "." for a in alts):
                raise ValueError(f"{path}:{line_no}: invalid ALT {alt_text!r}")
            for idx, alt in enumerate(alts, 1):
                kind = variant_type(ref, alt)
                if kind == "OTHER":
                    raise ValueError(f"{path}:{line_no}: unsupported non-SNP/non-INDEL allele {ref}>{alt}")
                key = (chrom, pos, ref, alt)
                if key in truth[sample]:
                    raise ValueError(f"{path}:{line_no}: duplicate truth allele {key}")
                truth[sample][key] = {
                    "type": kind,
                    "genotype_dosage": dosage(gt, idx),
                }
    if header is None:
        raise ValueError(f"{path}: empty truth set")
    return truth


def load_vcf(path, sample_name=None):
    calls = defaultdict(dict)
    sample_names = []
    multiallelic_sites = defaultdict(set)
    with open_text(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if line.startswith("##") or not line.strip():
                continue
            if line.startswith("#CHROM"):
                columns = line.rstrip("\n").split("\t")
                sample_names = columns[9:]
                if sample_name is not None and sample_name not in sample_names:
                    raise ValueError(f"{path}: sample {sample_name!r} not found; VCF samples: {sample_names}")
                if sample_name is None:
                    if len(sample_names) != 1:
                        raise ValueError(f"{path}: select --sample; found VCF samples {sample_names}")
                    sample_name = sample_names[0]
                sample_idx = 9 + sample_names.index(sample_name)
                continue
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 10:
                raise ValueError(f"{path}:{line_no}: expected a sample column")
            chrom, pos_text, _id, ref, alt_text = fields[:5]
            try:
                pos = int(pos_text)
            except ValueError as exc:
                raise ValueError(f"{path}:{line_no}: invalid position {pos_text!r}") from exc
            alts = alt_text.split(",")
            if len(alts) > 1:
                multiallelic_sites[sample_name].add((chrom, pos, ref))
            fmt = fields[8].split(":")
            sample_values = fields[sample_idx].split(":")
            gt_pos = fmt.index("GT") if "GT" in fmt else None
            gt = parse_gt(sample_values[gt_pos], f"{path}:{line_no}") if gt_pos is not None and gt_pos < len(sample_values) else None
            for idx, alt in enumerate(alts, 1):
                kind = variant_type(ref, alt)
                if kind == "OTHER":
                    continue
                key = (chrom, pos, ref, alt)
                if key in calls[sample_name]:
                    raise ValueError(f"{path}:{line_no}: duplicate called allele {key}")
                calls[sample_name][key] = {
                    "type": kind,
                    "genotype_dosage": dosage(gt, idx),
                }
    if not sample_names:
        raise ValueError(f"{path}: missing #CHROM header with sample columns")
    return calls, sample_names, multiallelic_sites


def ratio(numerator, denominator):
    return numerator / denominator if denominator else None


def compare(truth, calls, multiallelic_sites):
    report = {"samples": {}, "totals": {}}
    totals = defaultdict(lambda: defaultdict(int))
    sample_names = sorted(set(truth) | set(calls))
    for sample in sample_names:
        t = truth.get(sample, {})
        c = calls.get(sample, {})
        by_type = {}
        for kind in ("SNP", "INDEL"):
            truth_keys = {k for k, v in t.items() if v["type"] == kind}
            call_keys = {k for k, v in c.items() if v["type"] == kind}
            tp = truth_keys & call_keys
            fp = call_keys - truth_keys
            fn = truth_keys - call_keys
            gt_compared = gt_match = gt_discordant = 0
            for key in tp:
                expected = t[key]["genotype_dosage"]
                observed = c[key]["genotype_dosage"]
                if expected is not None and observed is not None:
                    gt_compared += 1
                    if expected == observed:
                        gt_match += 1
                    else:
                        gt_discordant += 1
            precision = ratio(len(tp), len(tp) + len(fp))
            recall = ratio(len(tp), len(tp) + len(fn))
            f1 = ratio(2 * precision * recall, precision + recall) if precision is not None and recall is not None and precision + recall else (0.0 if precision == 0 and recall == 0 else None)
            by_type[kind] = {
                "TP": len(tp), "FP": len(fp), "FN": len(fn),
                "precision": precision, "recall": recall, "F1": f1,
                "genotype_compared": gt_compared,
                "genotype_concordant": gt_match,
                "genotype_discordant": gt_discordant,
                "genotype_concordance": ratio(gt_match, gt_compared),
                "false_positives": [list(k) for k in sorted(fp)],
                "false_negatives": [list(k) for k in sorted(fn)],
            }
            for metric in ("TP", "FP", "FN", "genotype_compared", "genotype_concordant", "genotype_discordant"):
                totals[kind][metric] += by_type[kind][metric]
        report["samples"][sample] = {
            "SNP": by_type["SNP"],
            "INDEL": by_type["INDEL"],
            "multiallelic_sites": len(multiallelic_sites.get(sample, set())),
        }
    for kind in ("SNP", "INDEL"):
        v = totals[kind]
        p = ratio(v["TP"], v["TP"] + v["FP"])
        r = ratio(v["TP"], v["TP"] + v["FN"])
        f1 = ratio(2 * p * r, p + r) if p is not None and r is not None and p + r else (0.0 if p == 0 and r == 0 else None)
        report["totals"][kind] = {
            **dict(v),
            "precision": p, "recall": r, "F1": f1,
            "genotype_concordance": ratio(v["genotype_concordant"], v["genotype_compared"]),
        }
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--truth", required=True, help="TSV truth set")
    parser.add_argument("--vcf", required=True, help="normalized VCF/VCF.GZ")
    parser.add_argument("--sample", help="VCF sample name (required for multi-sample VCF)")
    parser.add_argument("--json", dest="json_path", help="write JSON report to this path (default: stdout)")
    args = parser.parse_args()
    try:
        truth = load_truth(args.truth)
        calls, vcf_samples, multiallelic = load_vcf(args.vcf, args.sample)
        if args.sample:
            selected = args.sample
            truth = {selected: truth.get(selected, {})}
            calls = {selected: calls.get(selected, {})}
            multiallelic = {selected: multiallelic.get(selected, set())}
        elif len(vcf_samples) == 1:
            selected = vcf_samples[0]
            truth = {selected: truth.get(selected, {})}
            calls = {selected: calls.get(selected, {})}
            multiallelic = {selected: multiallelic.get(selected, set())}
        else:
            raise ValueError("multi-sample VCFs require --sample")
        report = compare(truth, calls, multiallelic)
        output = json.dumps(report, indent=2, sort_keys=True) + "\n"
        if args.json_path:
            Path(args.json_path).write_text(output)
        else:
            sys.stdout.write(output)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
