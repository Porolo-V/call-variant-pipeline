import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).with_name("variant_metrics.py")
FIXTURES = Path(__file__).with_name("fixtures") / "variant_metrics"


class VariantMetricsTests(unittest.TestCase):
    def run_metrics(self, truth_name="truth.tsv", vcf_name="calls.vcf"):
        result = subprocess.run(
            [sys.executable, str(SCRIPT), "--truth", str(FIXTURES / truth_name),
             "--vcf", str(FIXTURES / vcf_name)],
            check=True, capture_output=True, text=True,
        )
        return json.loads(result.stdout)

    def test_snp_indel_multiallelic_and_genotype_metrics(self):
        report = self.run_metrics()
        sample = report["samples"]["sampleA"]
        self.assertEqual(
            (sample["SNP"]["TP"], sample["SNP"]["FP"], sample["SNP"]["FN"]),
            (4, 0, 1),
        )
        self.assertEqual(
            (sample["INDEL"]["TP"], sample["INDEL"]["FP"], sample["INDEL"]["FN"]),
            (1, 1, 0),
        )
        self.assertEqual(sample["SNP"]["genotype_concordant"], 3)
        self.assertEqual(sample["SNP"]["genotype_discordant"], 1)
        self.assertEqual(sample["multiallelic_sites"], 1)
        self.assertAlmostEqual(report["totals"]["SNP"]["recall"], 0.8)
        self.assertAlmostEqual(report["totals"]["INDEL"]["precision"], 0.5)

    def test_split_multiallelic_records_match_multiallelic_truth(self):
        report = self.run_metrics(vcf_name="calls.split.vcf")
        sample = report["samples"]["sampleA"]
        self.assertEqual(sample["SNP"]["TP"], 4)
        self.assertEqual(sample["SNP"]["FN"], 1)
        self.assertEqual(sample["multiallelic_sites"], 0)

    def test_requires_sample_for_multisample_vcf(self):
        with tempfile.TemporaryDirectory() as tmp:
            vcf = Path(tmp) / "multi.vcf"
            vcf.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tsampleA\tsampleB\n"
            )
            result = subprocess.run(
                [sys.executable, str(SCRIPT), "--truth", str(FIXTURES / "truth.tsv"), "--vcf", str(vcf)],
                capture_output=True, text=True,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("--sample", result.stderr)


if __name__ == "__main__":
    unittest.main()
