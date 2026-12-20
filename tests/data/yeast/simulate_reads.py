#!/usr/bin/env python3
"""Deterministic paired-end read simulator with SNP and anchored INDEL truth.

The simulator is intentionally small and dependency-free. It produces:
  hap: four SNPs and two INDELs, all present on a haploid genome;
  dip: four SNPs and two INDELs, with homozygous and heterozygous alleles.

INDELs are one-base insertions/deletions represented as left-anchored VCF
alleles. All truth coordinates refer to the unmodified reference.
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
    """Choose separated, unique ACGT sites in the reference window."""
    sites = []
    tries = 0
    while len(sites) < n:
        tries += 1
        if tries > 200000:
            raise SystemExit("could not find enough unique sites; widen the window")
        pos = rng.randint(start + flank, end - flank - 1)
        if any(abs(pos - s) < spacing for s in sites):
            continue
        kmer = ref[pos - 1 - k // 2: pos - 1 + k // 2]
        if len(kmer) != k or set(kmer) - set("ACGT"):
            continue
        if ref.count(kmer) != 1 or ref.count(revcomp(kmer)) != 0:
            continue
        if ref[pos - 1] not in "ACGT" or ref[pos] not in "ACGT":
            continue
        # Avoid repeat contexts so the anchored truth allele is already left-normalized.
        if ref[pos] == ref[pos - 2]:
            continue
        sites.append(pos)
    return sorted(sites)


def other_base(base, rng):
    return rng.choice([b for b in "ACGT" if b != base])


def apply_variants(ref, variants):
    """Apply non-overlapping (pos, REF, ALT) alleles to a reference sequence."""
    by_pos = {pos: (r, a) for pos, r, a in variants}
    out = []
    i = 1
    while i <= len(ref):
        if i in by_pos:
            r, a = by_pos[i]
            if ref[i - 1:i - 1 + len(r)] != r:
                raise ValueError(f"variant REF mismatch at {i}: expected {r}")
            out.append(a)
            i += len(r)
        else:
            out.append(ref[i - 1])
            i += 1
    return "".join(out)


def simulate(haplotypes, start, end, coverage, read_len, frag_mean, frag_sd, err, rng):
    """Return paired FASTQ strings from the reference-coordinate target window."""
    n_pairs = int(coverage * (end - start + 1) / (2 * read_len))
    q = "I" * read_len
    out1, out2 = [], []
    for i in range(1, n_pairs + 1):
        hap = haplotypes[rng.randrange(len(haplotypes))]
        flen = max(read_len + 20, int(rng.gauss(frag_mean, frag_sd)))
        s = rng.randint(start - 1, end - flen)
        frag = hap[s:s + flen]
        left, right = frag[:read_len], revcomp(frag)[:read_len]
        if rng.random() < 0.5:
            left, right = right, left
        reads = []
        for read in (left, right):
            read = list(read)
            for j in range(len(read)):
                if rng.random() < err:
                    read[j] = other_base(read[j], rng)
            reads.append("".join(read))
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
    ap.add_argument("--coverage", type=float, default=40)
    ap.add_argument("--read-len", type=int, default=150)
    ap.add_argument("--frag-mean", type=int, default=350)
    ap.add_argument("--frag-sd", type=int, default=30)
    ap.add_argument("--error-rate", type=float, default=0.0005)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()

    os.makedirs(a.out, exist_ok=True)
    rng = random.Random(a.seed)
    chrom, ref = read_fasta(a.ref)
    sites = pick_sites(ref, a.start, a.end, 12, rng)
    rng.shuffle(sites)
    hap_snp, dip_snp, hap_indel, dip_indel = sites[:4], sites[4:8], sites[8:10], sites[10:12]

    snp_alt = {p: other_base(ref[p - 1], rng) for p in sites[:8]}
    hap_snps = [(p, ref[p - 1], snp_alt[p]) for p in hap_snp]
    dip_snps = [(p, ref[p - 1], snp_alt[p]) for p in dip_snp]

    def make_indel(pos, insertion):
        anchor = ref[pos - 1]
        if insertion:
            choices = [b for b in "ACGT" if b != anchor and b != ref[pos - 2]]
            inserted = rng.choice(choices)
            return (pos, anchor, anchor + inserted)
        deleted = ref[pos]
        return (pos, anchor + deleted, anchor)

    hap_indels = [make_indel(p, i == 0) for i, p in enumerate(hap_indel)]
    dip_indels = [make_indel(p, i == 0) for i, p in enumerate(dip_indel)]

    # Diploid: first INDEL is homozygous, second is heterozygous.
    truth = []
    for p, r, alt in hap_snps:
        truth.append(("hap", chrom, p, r, alt, "1"))
    for p, r, alt in dip_snps:
        gt = "1/1" if p == dip_snp[0] or p == dip_snp[1] else "0/1"
        truth.append(("dip", chrom, p, r, alt, gt))
    for idx, (p, r, alt) in enumerate(hap_indels):
        truth.append(("hap", chrom, p, r, alt, "1"))
    for idx, (p, r, alt) in enumerate(dip_indels):
        truth.append(("dip", chrom, p, r, alt, "1/1" if idx == 0 else "0/1"))
    truth.sort(key=lambda t: (t[0], t[2]))

    hap_variants = hap_snps + hap_indels
    dip_hom = [dip_snps[0], dip_snps[1], dip_indels[0]]
    dip_het = [dip_snps[2], dip_snps[3], dip_indels[1]]
    samples = {
        "hap": [apply_variants(ref, hap_variants)],
        "dip": [apply_variants(ref, dip_hom + dip_het), apply_variants(ref, dip_hom)],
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
