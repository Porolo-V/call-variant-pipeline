import tempfile
import unittest
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "bin"))
from validate_reference import validate


class ReferenceValidationTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.fasta = self.root / "reference.fa"
        self.gbk = self.root / "annotation.gbk"

    def tearDown(self):
        self.tmp.cleanup()

    def write_pair(self, fasta_sequence="ACGTAC", gbk_sequence="ACGTAC", fasta_id="TEST.1"):
        self.fasta.write_text(f">{fasta_id} test reference\n{fasta_sequence}\n")
        self.gbk.write_text(
            "LOCUS       TEST         6 bp    DNA     linear\n"
            "ACCESSION   TEST\n"
            "VERSION     TEST.1\n"
            "COMMENT     Annotation source https://example.org/reference\\n"
            "FEATURES             Location/Qualifiers\n"
            "ORIGIN\n"
            + f"        1 {gbk_sequence.lower()}\n"
            + "//\n"
        )

    def test_identical_sequences_pass(self):
        self.write_pair()
        validate(self.fasta, self.gbk)

    def test_same_length_but_different_sequence_fails(self):
        self.write_pair(gbk_sequence="ACGTTC")
        with self.assertRaisesRegex(ValueError, "first differing 1-based position 5"):
            validate(self.fasta, self.gbk)

    def test_length_mismatch_fails(self):
        self.write_pair(gbk_sequence="ACGTA")
        with self.assertRaisesRegex(ValueError, "sequence length mismatch"):
            validate(self.fasta, self.gbk)

    def test_unmatched_accession_fails(self):
        self.write_pair(fasta_id="OTHER.1")
        with self.assertRaisesRegex(ValueError, "could not be matched uniquely"):
            validate(self.fasta, self.gbk)

    def test_bundled_references_match(self):
        root = Path(__file__).resolve().parent / "data"
        validate(root / "ref/REL606.fa", root / "ref/REL606.gbk")
        validate(root / "yeast/ref/chrIV.fa", root / "yeast/ref/chrIV.gbk")


if __name__ == "__main__":
    unittest.main(verbosity=2)
