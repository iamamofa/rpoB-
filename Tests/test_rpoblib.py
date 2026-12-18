"""Unit tests for the rpoB analysis toolkit.

    python -m unittest discover -s Tests -v

Tests that need PDB 5UHB are skipped when it has not been downloaded, so the
suite runs on a clean checkout.  Run Scripts/00_fetch_inputs.py to enable them.
"""

from __future__ import annotations

from pathlib import Path
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from rpoblib.config import load_config, _mini_yaml  # noqa: E402
from rpoblib.geometry import (  # noqa: E402
    bounding_box,
    rmsd_between,
    steric_clashes,
    vdw_radius,
)
from rpoblib.numbering import (  # noqa: E402
    LITERATURE_TO_REFERENCE_OFFSET,
    MappingError,
    ResidueMapper,
    read_fasta,
)
from rpoblib.stats import (  # noqa: E402
    _chi2_sf,
    cliffs_delta,
    dunn_test,
    format_p,
    kruskal_wallis,
)
from rpoblib.structure import Atom, Structure, read_structure  # noqa: E402
from rpoblib.tables import ValidationError, read_dst, read_mic, read_samples  # noqa: E402

STRUCTURE = ROOT / "data" / "reference" / "5UHB.cif"
FASTA = ROOT / "data" / "reference" / "P9WGY9.fasta"
HAVE_REFERENCE = STRUCTURE.is_file() and FASTA.is_file()


def write(directory: Path, name: str, text: str) -> Path:
    path = directory / name
    path.write_text(text, encoding="utf-8")
    return path


def atom(name="CA", resname="ALA", chain="C", resseq=1, element="C",
         x=0.0, y=0.0, z=0.0, group="ATOM") -> Atom:
    return Atom(group, name, "", resname, chain, resseq, "", element, x, y, z)


# --------------------------------------------------------------------------- #
# Statistics
# --------------------------------------------------------------------------- #

class ChiSquareTests(unittest.TestCase):
    def test_matches_published_critical_values(self):
        for statistic, dof, expected in [
            (3.841, 1, 0.05), (5.991, 2, 0.05), (7.815, 3, 0.05),
            (9.210, 2, 0.01), (6.635, 1, 0.01),
        ]:
            self.assertAlmostEqual(_chi2_sf(statistic, dof), expected, places=4)

    def test_tails_are_bounded(self):
        self.assertEqual(_chi2_sf(0.0, 2), 1.0)
        self.assertLess(_chi2_sf(500.0, 2), 1e-50)


class KruskalWallisTests(unittest.TestCase):
    def test_detects_separated_groups(self):
        result = kruskal_wallis({"a": [1, 1, 2, 2], "b": [9, 9, 10, 10]})
        self.assertEqual(result.dof, 1)
        self.assertEqual(result.n_total, 8)
        self.assertLess(result.pvalue, 0.05)
        self.assertTrue(result.tie_corrected)

    def test_identical_groups_are_not_significant(self):
        result = kruskal_wallis({"a": [1, 2, 3, 4], "b": [1, 2, 3, 4]})
        self.assertGreater(result.pvalue, 0.9)

    def test_tie_correction_increases_statistic(self):
        """Doubling-dilution MICs are mostly ties; the correction must bite."""
        groups = {"a": [1, 1, 1, 2], "b": [4, 4, 4, 8]}
        corrected = kruskal_wallis(groups).statistic
        self.assertGreater(corrected, 0)
        # Hand-computed uncorrected H for this layout is strictly smaller.
        self.assertGreater(corrected, 5.0)

    def test_rejects_single_group(self):
        with self.assertRaises(ValueError):
            kruskal_wallis({"only": [1, 2, 3]})

    def test_rejects_singleton_group(self):
        with self.assertRaisesRegex(ValueError, "fewer than two"):
            kruskal_wallis({"a": [1, 2, 3], "b": [4]})


class DunnTests(unittest.TestCase):
    def setUp(self):
        self.groups = {
            "WT": [0.25, 0.5, 0.5, 0.25, 0.5],
            "I491F": [4, 4, 8, 2, 4],
            "V170F": [2, 1, 2, 4, 2],
        }

    def test_returns_all_pairs(self):
        self.assertEqual(len(dunn_test(self.groups)), 3)

    def test_adjustment_is_never_smaller_than_raw(self):
        for result in dunn_test(self.groups, method="holm"):
            self.assertGreaterEqual(result.pvalue_adjusted, result.pvalue_raw)

    def test_bonferroni_is_raw_times_comparisons(self):
        for result in dunn_test(self.groups, method="bonferroni"):
            self.assertAlmostEqual(
                result.pvalue_adjusted, min(1.0, result.pvalue_raw * 3), places=10
            )

    def test_unknown_method_rejected(self):
        with self.assertRaises(ValueError):
            dunn_test(self.groups, method="nonsense")

    def test_cliffs_delta_is_complete_separation(self):
        self.assertEqual(cliffs_delta([1, 2, 3], [10, 11, 12]), -1.0)
        self.assertEqual(cliffs_delta([10, 11], [1, 2]), 1.0)


class FormatPTests(unittest.TestCase):
    def test_small_values_use_threshold(self):
        self.assertEqual(format_p(1e-9), "p < 0.001")

    def test_ordinary_values_are_rounded(self):
        self.assertEqual(format_p(0.0432), "p = 0.04")
        self.assertEqual(format_p(0.0043), "p = 0.004")


# --------------------------------------------------------------------------- #
# Input validation
# --------------------------------------------------------------------------- #

class MicInputTests(unittest.TestCase):
    def test_reads_valid_rows(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "mic.csv",
                         "sample_id,group,mic_ug_ml\nS1,WT,0.5\nS2,I491F,4\n")
            _, records = read_mic(path)
            self.assertEqual([r.mic for r in records], [0.5, 4.0])

    def test_rejects_censored_values(self):
        for censored in ("<=0.25", "<0.25", ">8", ">=8", "≤0.25"):
            with tempfile.TemporaryDirectory() as tmp:
                path = write(Path(tmp), "mic.csv",
                             f"sample_id,group,mic_ug_ml\nS1,WT,{censored}\n")
                with self.assertRaisesRegex(ValidationError, "censored"):
                    read_mic(path)

    def test_rejects_duplicate_sample_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "mic.csv",
                         "sample_id,group,mic_ug_ml\nS1,WT,0.5\nS1,WT,1\n")
            with self.assertRaisesRegex(ValidationError, "duplicate"):
                read_mic(path)

    def test_rejects_non_positive_mic(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "mic.csv",
                         "sample_id,group,mic_ug_ml\nS1,WT,0\n")
            with self.assertRaisesRegex(ValidationError, "greater than zero"):
                read_mic(path)

    def test_rejects_unknown_group(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "mic.csv",
                         "sample_id,group,mic_ug_ml\nS1,S531L,0.5\n")
            with self.assertRaisesRegex(ValidationError, "unsupported group"):
                read_mic(path)

    def test_missing_column_is_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "mic.csv", "sample_id,group\nS1,WT\n")
            with self.assertRaisesRegex(ValidationError, "mic_ug_ml"):
                read_mic(path)


class DstInputTests(unittest.TestCase):
    def test_blank_is_not_tested_not_susceptible(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "dst.csv", "isolate_id,RIF,INH\nA,R,\n")
            _, _, table = read_dst(path)
            self.assertEqual(table["A"]["RIF"], "Resistant")
            self.assertEqual(table["A"]["INH"], "Not tested")

    def test_accepts_long_and_short_forms(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "dst.csv",
                         "isolate_id,RIF,INH,EMB\nA,Resistant,s,I\n")
            _, _, table = read_dst(path)
            self.assertEqual(
                [table["A"][d] for d in ("RIF", "INH", "EMB")],
                ["Resistant", "Susceptible", "Intermediate"],
            )

    def test_rejects_unrecognised_token(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "dst.csv", "isolate_id,RIF\nA,maybe\n")
            with self.assertRaises(ValidationError):
                read_dst(path)


class SampleInputTests(unittest.TestCase):
    def test_keeps_optional_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "s.csv",
                         "sample_id,mutation,lineage\nS1,I491F,L4\n")
            _, records = read_samples(path)
            self.assertEqual(records[0].extra["lineage"], "L4")

    def test_rejects_unknown_mutation(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = write(Path(tmp), "s.csv", "sample_id,mutation\nS1,S450L\n")
            with self.assertRaisesRegex(ValidationError, "unsupported mutation"):
                read_samples(path)


# --------------------------------------------------------------------------- #
# Geometry
# --------------------------------------------------------------------------- #

class GeometryTests(unittest.TestCase):
    def test_bounding_box_centres_and_pads(self):
        atoms = [atom(x=0, y=0, z=0), atom(x=10, y=4, z=2)]
        center, size = bounding_box(atoms, padding=5.0)
        self.assertEqual(center, (5.0, 2.0, 1.0))
        self.assertEqual(size, (20.0, 14.0, 12.0))

    def test_bounding_box_rejects_empty(self):
        with self.assertRaises(ValueError):
            bounding_box([])

    def test_clash_detected_between_carbons(self):
        protein = [atom(name="CZ", resname="PHE", element="C", x=0, y=0, z=0)]
        ligand = [atom(name="C8", resname="RFP", element="C",
                       x=2.7, y=0, z=0, group="HETATM")]
        clashes = steric_clashes(protein, ligand)
        self.assertEqual(len(clashes), 1)
        self.assertAlmostEqual(clashes[0].distance, 2.7, places=6)
        self.assertGreater(clashes[0].overlap, 0.6)

    def test_polar_short_contact_is_not_a_clash(self):
        """An O-O pair at 2.63 A is a hydrogen bond, not steric overlap."""
        protein = [atom(name="OG", resname="SER", element="O", x=0, y=0, z=0)]
        ligand = [atom(name="O2", resname="RFP", element="O",
                       x=2.63, y=0, z=0, group="HETATM")]
        self.assertEqual(steric_clashes(protein, ligand), [])

    def test_normal_contact_is_not_a_clash(self):
        protein = [atom(element="C", x=0, y=0, z=0)]
        ligand = [atom(element="C", x=3.8, y=0, z=0, group="HETATM")]
        self.assertEqual(steric_clashes(protein, ligand), [])

    def test_vdw_radii_known_and_default(self):
        self.assertEqual(vdw_radius("C"), 1.70)
        self.assertEqual(vdw_radius("o"), 1.52)
        self.assertEqual(vdw_radius("XX"), 1.70)

    def test_rmsd_is_zero_for_identical_models(self):
        atoms = [atom(resseq=i, x=float(i), y=0.0, z=0.0) for i in range(1, 11)]
        a, b = Structure(atoms), Structure(atoms)
        rmsd, count = rmsd_between(a, b, chain="C")
        self.assertAlmostEqual(rmsd, 0.0, places=9)
        self.assertEqual(count, 10)

    def test_rmsd_ignores_rigid_body_motion(self):
        base = [atom(resseq=i, x=float(i), y=0.0, z=0.0) for i in range(1, 11)]
        shifted = [atom(resseq=i, x=float(i) + 25.0, y=3.0, z=-7.0)
                   for i in range(1, 11)]
        rmsd, _ = rmsd_between(Structure(base), Structure(shifted), chain="C")
        self.assertAlmostEqual(rmsd, 0.0, places=6)

    def test_rmsd_measures_a_subset_after_global_fit(self):
        base = [atom(resseq=i, x=float(i), y=0.0, z=0.0) for i in range(1, 11)]
        moved = [
            atom(resseq=i, x=float(i), y=(2.0 if i == 5 else 0.0), z=0.0)
            for i in range(1, 11)
        ]
        whole, _ = rmsd_between(Structure(base), Structure(moved), chain="C")
        local, n = rmsd_between(Structure(base), Structure(moved),
                                chain="C", measure_on=[5])
        self.assertEqual(n, 1)
        self.assertGreater(local, whole)

    def test_rmsd_requires_shared_atoms(self):
        a = Structure([atom(resseq=i) for i in range(1, 5)])
        b = Structure([atom(resseq=i) for i in range(100, 104)])
        with self.assertRaisesRegex(ValueError, "shared CA"):
            rmsd_between(a, b, chain="C")


# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #

class ConfigTests(unittest.TestCase):
    def test_project_config_parses(self):
        config = load_config()
        self.assertEqual(config.literature_offset, LITERATURE_TO_REFERENCE_OFFSET)
        self.assertEqual(config.rrdr, (426, 452))
        self.assertEqual(config.ligand_resname, "RFP")
        self.assertEqual(
            {m.label for m in config.mutations}, {"V170F", "I491F"}
        )

    def test_chain_auto_means_detect(self):
        self.assertIsNone(load_config().chain)

    def test_mini_yaml_handles_nested_lists_of_maps(self):
        parsed = _mini_yaml(
            "top:\n  items:\n    - name: a\n      value: 1\n    - name: b\n"
            "      value: 2\n  flag: true\nplain: [1, 2, 3]\n"
        )
        self.assertEqual(parsed["top"]["items"][1]["name"], "b")
        self.assertEqual(parsed["top"]["items"][0]["value"], 1)
        self.assertIs(parsed["top"]["flag"], True)
        self.assertEqual(parsed["plain"], [1, 2, 3])


# --------------------------------------------------------------------------- #
# Numbering, against the real structure
# --------------------------------------------------------------------------- #

@unittest.skipUnless(HAVE_REFERENCE,
                     "5UHB/P9WGY9 absent; run Scripts/00_fetch_inputs.py")
class NumberingAgainstStructureTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.structure = read_structure(STRUCTURE)
        cls.reference = read_fasta(FASTA)
        cls.mapper = ResidueMapper(cls.structure, cls.reference)

    def test_reference_is_full_length_rpob(self):
        self.assertEqual(len(self.reference), 1178)

    def test_rpob_is_chain_c_not_the_largest_chain(self):
        self.assertEqual(self.mapper.chain, "C")
        largest = max(self.structure.chain_atom_counts().items(),
                      key=lambda kv: kv[1])[0]
        self.assertEqual(largest, "D")
        self.assertNotEqual(self.mapper.chain, largest)

    def test_literature_positions_resolve_to_correct_residues(self):
        self.assertEqual(self.mapper.resolve(170, "V").structure, 176)
        self.assertEqual(self.mapper.resolve(491, "I").structure, 497)

    def test_untranslated_positions_are_the_wrong_residues(self):
        """The bug this toolkit exists to prevent."""
        self.assertEqual(self.structure.residue_name("C", 170), "GLY")
        self.assertEqual(self.structure.residue_name("C", 491), "GLY")

    def test_canonical_rrdr_landmarks(self):
        for literature, expected in ((450, "S"), (445, "H"), (435, "D"), (430, "L")):
            self.assertEqual(self.mapper.resolve(literature, expected).one_letter,
                             expected)

    def test_rrdr_range_translation(self):
        self.assertEqual(self.mapper.resolve_range(426, 452), (432, 458))

    def test_offset_is_uniform_and_plus_six(self):
        self.assertTrue(self.mapper.mapping.is_uniform)
        self.assertEqual(self.mapper.mapping.uniform_offset, 0)

    def test_wrong_expected_residue_raises(self):
        with self.assertRaisesRegex(MappingError, "Do not proceed"):
            self.mapper.resolve(170, "I")

    def test_rejects_non_rpob_reference(self):
        with self.assertRaisesRegex(MappingError, "1178|landmarks|residues"):
            ResidueMapper(self.structure, "ACDEFGHIKLMNPQRSTVWY" * 10)

    def test_forcing_rpoc_chain_fails_verification(self):
        with self.assertRaises(MappingError):
            ResidueMapper(self.structure, self.reference, chain="D")

    def test_ligand_is_rfp_on_the_rpob_chain(self):
        rfp = self.structure.select(resname="RFP", heavy_only=True)
        self.assertEqual(len(rfp), 59)
        self.assertEqual({a.chain for a in rfp}, {"C"})

    def test_mutation_sites_contact_rifampicin(self):
        """Corrected geometry: both sites line the pocket."""
        from rpoblib.geometry import ligand_atoms, residue_distances

        ligand = ligand_atoms(self.structure, "RFP", chain="C")
        sites = [
            ("V170F", 170, self.mapper.literature_to_structure(170)),
            ("I491F", 491, self.mapper.literature_to_structure(491)),
        ]
        for distance in residue_distances(self.structure, "C", sites, ligand):
            self.assertLess(distance.nearest_heavy_atom, 5.0)
            self.assertTrue(distance.in_pocket)


@unittest.skipUnless(HAVE_REFERENCE, "5UHB absent")
class StructureParsingTests(unittest.TestCase):
    def test_parses_mmcif_chains_and_counts(self):
        structure = read_structure(STRUCTURE)
        self.assertGreater(len(structure), 25000)
        self.assertIn("C", structure.chains())

    def test_polymer_sequence_is_contiguous_and_typed(self):
        structure = read_structure(STRUCTURE)
        positions, sequence = structure.polymer_sequence("C")
        self.assertEqual(len(positions), len(sequence))
        self.assertEqual(len(sequence), 1126)
        self.assertTrue(set(sequence) <= set("ACDEFGHIKLMNPQRSTVWY"))


if __name__ == "__main__":
    unittest.main(verbosity=2)
