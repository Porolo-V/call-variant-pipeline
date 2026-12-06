#!/usr/bin/env python3
"""Simulate paired-end Illumina-like reads with a KNOWN truth set (no dependencies).

Two samples are produced from one reference window:
  hap : haploid  (ploidy 1) - every variant is present on the only haplotype
  dip : diploid  (ploidy 2) - some variants on both haplotypes (1/1), some on one (0/1)

Everything is deterministic for a given --seed (including the gzip bytes).
Limitations (by design): uniform coverage, constant base quality, only random
substitution errors, SNPs only. It tests the pipeline's logic, not real-world accuracy.
"""
import argparse
import gzip
import os
import random

COMP = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMP)[::-1]


def read_fasta(path):
    name, parts = None, []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    break
                name = line[1:].split()[0]
            else:
                parts.append(line.strip())
    return name, "".join(parts).upper()


def pick_sites(ref, start, end, n, rng, flank=1000, spacing=2000, k=60):
    """Choose n positions (1-based) whose surrounding k-mer is ACGT-only and unique
    in the whole reference on both strands, so that reads map there unambiguously."""
    sites = []
    tries = 0
    while len(sites) < n:
        tries += 1
        if tries > 100000:
            raise SystemExit("could not find enough unique sites; widen the window")
        pos = rng.randint(start + flank, end - flank)
        if any(abs(pos - s) < spacing for s in sites):
            continue
        kmer = ref[pos - 1 - k // 2: pos - 1 + k // 2]
        if len(kmer) != k or set(kmer) - set("ACGT"):
            continue
        if ref.count(kmer) != 1 or ref.count(revcomp(kmer)) != 0:
            continue
        sites.append(pos)
    return sorted(sites)


def other_base(base, rng):
    return rng.choice([b for b in "ACGT" if b != base])


def apply_snps(ref, snps):
    seq = list(ref)
    for pos, alt in snps:
        seq[pos - 1] = alt
    return "".join(seq)


def simulate(haplotypes, start, end, coverage, read_len, frag_mean, frag_sd, err, rng):
    """Return (fastq1, fastq2) strings. Window is 0-based [start-1, end)."""
    n_pairs = int(coverage * (end - start + 1) / (2 * read_len))
    q = "I" * read_len
    out1, out2 = [], []
    for i in range(1, n_pairs + 1):
        hap = haplotypes[rng.randrange(len(haplotypes))]
        flen = max(read_len + 20, int(rng.gauss(frag_mean, frag_sd)))
        s = rng.randint(start - 1, end - flen)
        frag = hap[s:s + flen]
        left, right = frag[:read_len], revcomp(frag)[:read_len]
        if rng.random() < 0.5:           # fragment came from the other strand
            left, right = right, left
        reads = []
        for r in (left, right):
            r = list(r)
            for j in range(len(r)):
                if rng.random() < err:
                    r[j] = other_base(r[j], rng)
            reads.append("".join(r))
        out1.append(f"@{{S}}.{i}/1\n{reads[0]}\n+\n{q}\n")
        out2.append(f"@{{S}}.{i}/2\n{reads[1]}\n+\n{q}\n")
    return "".join(out1), "".join(out2)


def write_gz(path, text):
    with open(path, "wb") as f:
        f.write(gzip.compress(text.encode(), compresslevel=9, mtime=0))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--start", type=int, default=200000)
    ap.add_argument("--end", type=int, default=300000)
    ap.add_argument("--coverage", type=float, default=30)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--frag-mean", type=int, default=350)
    ap.add_argument("--frag-sd", type=int, default=30)
    ap.add_argument("--error-rate", type=float, default=0.001)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    rng = random.Random(a.seed)
    chrom, ref = read_fasta(a.ref)
    sites = pick_sites(ref, a.start, a.end, 8, rng)
    rng.shuffle(sites)
    hap_sites = sorted(sites[:4])                       # haploid sample: 4 SNPs
    dip_hom, dip_het = sorted(sites[4:6]), sorted(sites[6:8])

    alt = {p: other_base(ref[p - 1], rng) for p in sites}
    truth = []
    for p in hap_sites:
        truth.append(("hap", chrom, p, ref[p - 1], alt[p], "1"))
    for p in dip_hom:
        truth.append(("dip", chrom, p, ref[p - 1], alt[p], "1/1"))
    for p in dip_het:
        truth.append(("dip", chrom, p, ref[p - 1], alt[p], "0/1"))
    truth.sort(key=lambda t: (t[0], t[2]))

    samples = {
        "hap": [apply_snps(ref, [(p, alt[p]) for p in hap_sites])],
        "dip": [apply_snps(ref, [(p, alt[p]) for p in dip_hom + dip_het]),   # haplotype A: hom + het
                apply_snps(ref, [(p, alt[p]) for p in dip_hom])],            # haplotype B: hom only
    }
    for name, haps in samples.items():
        r1, r2 = simulate(haps, a.start, a.end, a.coverage, a.read_len,
                          a.frag_mean, a.frag_sd, a.error_rate, rng)
        write_gz(os.path.join(a.out, f"{name}_1.fastq.gz"), r1.replace("{S}", name))
        write_gz(os.path.join(a.out, f"{name}_2.fastq.gz"), r2.replace("{S}", name))

    with open(os.path.join(a.out, "truth.tsv"), "w") as f:
        f.write("sample\tchrom\tpos\tref\talt\tgenotype\n")
        for t in truth:
            f.write("\t".join(map(str, t)) + "\n")
    print(open(os.path.join(a.out, "truth.tsv")).read())


if __name__ == "__main__":
    main()
