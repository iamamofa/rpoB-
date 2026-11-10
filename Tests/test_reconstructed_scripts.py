import csv
from io import BytesIO
import importlib.util
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]


def load_script(name, relative_path):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


class GenomicsSummaryTests(unittest.TestCase):
    def test_validates_and_summarizes_mutation_groups(self):
        module = load_script("summarize_samples", "Scripts/Genomics/summarize_samples.py")
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "samples.csv"
            source.write_text(
                "sample_id,mutation,lineage,resistance_class\n"
                "S1,I491F,L4,MDR\n"
                "S2,V170F,L2,XDR\n",
                encoding="utf-8",
            )
            fields, rows = module.load_samples(source)
            output = root / "summary.csv"
            module.write_summary(output, rows, fields)
            with output.open(newline="", encoding="utf-8") as handle:
                result = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 2)
            self.assertIn(
                {"dimension": "mutation", "category": "I491F", "n_samples": "1"},
                result,
            )
            self.assertIn(
                {"dimension": "lineage", "category": "L2", "n_samples": "1"},
                result,
            )

    def test_rejects_duplicate_samples(self):
        module = load_script("summarize_samples_dup", "Scripts/Genomics/summarize_samples.py")
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "samples.csv"
            source.write_text(
                "sample_id,mutation\nS1,I491F\nS1,V170F\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "Duplicate"):
                module.load_samples(source)


class MicInputTests(unittest.TestCase):
    def test_reads_positive_numeric_measurements(self):
        module = load_script("analyze_mic", "Scripts/Phenotypic/analyze_mic.py")
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "mic.csv"
            source.write_text(
                "sample_id,group,mic_ug_ml\nS1,WT,0.5\nS2,I491F,4\n",
                encoding="utf-8",
            )
            self.assertEqual(
                module.read_measurements(source),
                [("S1", "WT", 0.5), ("S2", "I491F", 4.0)],
            )

    def test_rejects_censored_measurements(self):
        module = load_script("analyze_mic_censored", "Scripts/Phenotypic/analyze_mic.py")
        with tempfile.TemporaryDirectory() as temporary:
            source = Path(temporary) / "mic.csv"
            source.write_text(
                "sample_id,group,mic_ug_ml\nS1,WT,<=0.25\n",
                encoding="utf-8",
            )
            with self.assertRaisesRegex(ValueError, "uncensored"):
                module.read_measurements(source)


class UtilityScriptTests(unittest.TestCase):
    def test_parses_vina_best_mode_score(self):
        module = load_script("run_vina", "Scripts/Docking/run_vina.py")
        output = " mode | affinity | dist from best mode\n   1    -9.5       0.000\n"
        match = module.SCORE_LINE.search(output)
        self.assertIsNotNone(match)
        self.assertEqual(float(match.group(1)), -9.5)

    def test_parses_ena_manifest_response(self):
        module = load_script("fetch_ena_manifest", "Scripts/Genomics/fetch_ena_manifest.py")
        response = (
            b"run_accession\tsample_accession\tfastq_ftp\tfastq_md5\tlibrary_layout\n"
            b"ERR1\tSAMEA1\tftp.example/a.fastq.gz\tabc\tSINGLE\n"
        )
        with patch.object(module, "urlopen", return_value=BytesIO(response)):
            rows = module.fetch_manifest("PRJEB83872")
        self.assertEqual(rows[0]["run_accession"], "ERR1")
        self.assertEqual(rows[0]["library_layout"], "SINGLE")


if __name__ == "__main__":
    unittest.main()
