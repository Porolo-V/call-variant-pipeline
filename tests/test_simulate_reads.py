import csv
import gzip
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).parent / "data" / "yeast" / "simulate_reads.py"


class YeastSimulatorTests(unittest.TestCase):
    def test_generates_deterministic_paired_reads_and_snp_indel_truth(self):
        rng = random.Random(731)
        reference = "".join(rng.choice("ACGT") for _ in range(100000))
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "reference.fa"
            fasta.write_text(">chrTest\n" + "\n".join(
                reference[i:i + 80] for i in range(0, len(reference), 80)
            ) + "\n")
            outputs = [root / "one", root / "two"]
            for out in outputs:
                subprocess.run([
                    sys.executable, str(SCRIPT),
                    "--ref", str(fasta), "--out", str(out),
                    "--start", "5000", "--end", "95000",
                    "--coverage", "2", "--read-len", "75", "--seed", "42",
                ], check=True, capture_output=True, text=True)

            truth_files = [(out / "truth.tsv").read_bytes() for out in outputs]
            self.assertEqual(truth_files[0], truth_files[1])
            rows = list(csv.DictReader(
                (outputs[0] / "truth.tsv").open(), delimiter="\t"
            ))
            self.assertEqual(len(rows), 12)
            for sample in ("hap", "dip"):
                sample_rows = [r for r in rows if r["sample"] == sample]
                self.assertEqual(len(sample_rows), 6)
                snps = [r for r in sample_rows if len(r["ref"]) == len(r["alt"]) == 1]
                indels = [r for r in sample_rows if len(r["ref"]) != len(r["alt"])]
                self.assertEqual(len(snps), 4)
                self.assertEqual(len(indels), 2)
                for suffix in ("1", "2"):
                    path = outputs[0] / f"{sample}_{suffix}.fastq.gz"
                    with gzip.open(path, "rt") as handle:
                        header = handle.readline()
                        sequence = handle.readline().strip()
                        self.assertTrue(header.startswith("@"))
                        self.assertEqual(len(sequence), 75)
            for suffix in ("hap_1.fastq.gz", "hap_2.fastq.gz",
                           "dip_1.fastq.gz", "dip_2.fastq.gz"):
                self.assertEqual(
                    (outputs[0] / suffix).read_bytes(),
                    (outputs[1] / suffix).read_bytes(),
                )


if __name__ == "__main__":
    unittest.main()
