#!/usr/bin/env python3
"""Build WT and mutant rpoB models with real side-chain geometry.

Run inside PyMOL:

    pymol -cq Scripts/Structural/build_models.py -- --outdir results/structures

Reads results/structural/residue_mapping.json, so the positions mutated are
the verified author-numbered ones (C:176, C:497), never the raw literature
numbers.  Run map_residues.py first.

Why the mutagenesis wizard and not `alter`
------------------------------------------
``alter ... resn='PHE'`` renames a residue.  It does not add the CG, CD1, CD2,
CE1, CE2 or CZ atoms that a phenylalanine ring needs, and ``rebuild`` only
refreshes the display.  The result is a residue labelled PHE carrying valine
or isoleucine atoms - it will dock, minimise and report scores while being
chemically wrong.  The wizard builds the side chain and picks a rotamer.
"""

from __future__ import annotations

import argparse
import json
import os
from pathlib import Path
import sys

try:
    from pymol import cmd
except ImportError:  # pragma: no cover
    sys.stderr.write(
        "ERROR: this script must be run inside PyMOL:\n"
        "  pymol -cq Scripts/Structural/build_models.py -- --outdir results/structures\n"
    )
    raise SystemExit(2)

def find_project_root() -> Path:
    """Locate the repository root from inside a PyMOL session.

    PyMOL executes scripts with ``__file__`` bound to its own package, so the
    usual ``Path(__file__).parents[2]`` is unavailable here.  Resolution order:
    the RPOB_ROOT environment variable, the script path in sys.argv, then the
    nearest ancestor of the working directory containing rpoblib/.
    """
    marker = Path("rpoblib") / "__init__.py"
    candidates: list[Path] = []

    env_root = os.environ.get("RPOB_ROOT")
    if env_root:
        candidates.append(Path(env_root).expanduser().resolve())

    for arg in sys.argv:
        if arg.endswith(".py") and Path(arg).is_file():
            parents = Path(arg).resolve().parents
            if len(parents) >= 3:
                candidates.append(parents[2])

    cwd = Path.cwd().resolve()
    candidates.extend([cwd, *cwd.parents])

    for candidate in candidates:
        if (candidate / marker).is_file():
            return candidate
    raise RuntimeError(
        "Could not locate the project root (no rpoblib/ found). "
        "Run from the repository, or set RPOB_ROOT=/path/to/rpoB-"
    )


PROJECT_ROOT = find_project_root()
sys.path.insert(0, str(PROJECT_ROOT))

from rpoblib.config import load_config  # noqa: E402

MIN_PHE_SIDECHAIN_ATOMS = {"CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"}


def parse_args(argv: list[str]) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=None)
    parser.add_argument("--mapping", default=None,
                        help="residue_mapping.json (default: results/structural/)")
    parser.add_argument("--outdir", default=None,
                        help="Output directory (default: results/structures)")
    parser.add_argument("--keep-ligand", action="store_true",
                        help="Keep the crystallographic ligand in the saved models")
    parser.add_argument("--rotamer", type=int, default=1,
                        help="1-based rotamer index to select (default: 1, best-scoring)")
    return parser.parse_args(argv)


def load_mapping(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(
            f"{path} not found. Run Scripts/Structural/map_residues.py first: "
            "the mutation positions must be verified against the structure "
            "before any model is built."
        )
    return json.loads(path.read_text(encoding="utf-8"))


def verify_side_chain(obj: str, chain: str, position: int, expect: str) -> None:
    """Confirm the built residue really carries the mutant side chain."""
    selection = f"{obj} and chain {chain} and resi {position}"
    model = cmd.get_model(selection)
    if not model.atom:
        raise ValueError(f"{selection} is empty after mutagenesis")
    names = {atom.resn for atom in model.atom}
    if names != {expect}:
        raise ValueError(
            f"{selection} has residue name(s) {sorted(names)}, expected {expect}"
        )
    atoms = {atom.name for atom in model.atom}
    missing = MIN_PHE_SIDECHAIN_ATOMS - atoms
    if expect == "PHE" and missing:
        raise ValueError(
            f"{selection} is named PHE but is missing side-chain atoms "
            f"{sorted(missing)}. The residue was renamed rather than rebuilt; "
            "the model is chemically invalid and must not be docked."
        )


def main(argv: list[str]) -> int:
    args = parse_args(argv)
    config = load_config(args.config)

    mapping_path = Path(args.mapping) if args.mapping else (
        config.root / "results" / "structural" / "residue_mapping.json"
    )
    outdir = Path(args.outdir) if args.outdir else (config.root / "results" / "structures")

    mapping = load_mapping(mapping_path)
    chain = mapping["rpoB_chain"]
    structure_path = Path(mapping["structure"])
    if not structure_path.is_absolute():
        structure_path = config.root / structure_path
    if not structure_path.is_file():
        raise FileNotFoundError(f"Structure not found: {structure_path}")

    outdir.mkdir(parents=True, exist_ok=True)

    print(f"Loading {structure_path.name}; rpoB is chain {chain}")
    cmd.reinitialize()
    cmd.set("retain_order", 1)
    cmd.set("pdb_retain_ids", 0)
    cmd.load(str(structure_path), "complex")

    # Re-verify identity here too: the mapping file may be stale relative to
    # the structure on disk.
    for record in mapping["mutations"]:
        position = record["structure_position"]
        expected = record["wild_type_three_letter"]
        model = cmd.get_model(f"complex and chain {chain} and resi {position} and name CA")
        if not model.atom:
            raise ValueError(f"No CA atom at {chain}:{position}")
        found = model.atom[0].resn
        if found != expected:
            raise ValueError(
                f"{record['label']}: expected {expected} at {chain}:{position}, "
                f"found {found}. residue_mapping.json does not match this "
                "structure; re-run map_residues.py."
            )
        print(f"  verified {record['label']}: {chain}:{position} is {found}")

    keep = "" if args.keep_ligand else " and polymer.protein"
    cmd.create("WT_rpoB", f"complex and chain {chain}{keep}")
    cmd.save(str(outdir / "WT_rpoB.pdb"), "WT_rpoB")
    print(f"  saved WT_rpoB.pdb ({cmd.count_atoms('WT_rpoB')} atoms)")

    for record in mapping["mutations"]:
        label = record["label"]
        position = record["structure_position"]
        target = "PHE" if record["mutant"].upper() == "F" else record["mutant"].upper()

        cmd.delete(label)
        cmd.create(label, "WT_rpoB")

        cmd.wizard("mutagenesis")
        wizard = cmd.get_wizard()
        wizard.set_mode(target)
        wizard.do_select(f"/{label}//{chain}/{position}")
        try:
            wizard.set_hyd("auto")
        except Exception:
            pass
        if args.rotamer > 1:
            try:
                for _ in range(args.rotamer - 1):
                    wizard.do_state(1)
            except Exception:
                pass
        wizard.apply()
        cmd.set_wizard()

        verify_side_chain(label, chain, position, target)
        destination = outdir / f"{label}_rpoB.pdb"
        cmd.save(str(destination), label)
        print(
            f"  saved {destination.name}: {chain}:{position} "
            f"{record['wild_type_three_letter']} -> {target} "
            f"({cmd.count_atoms(label)} atoms, side chain rebuilt)"
        )

    manifest = {
        "chain": chain,
        "source_structure": str(structure_path),
        "ligand_retained": bool(args.keep_ligand),
        "models": {
            "WT": str(outdir / "WT_rpoB.pdb"),
            **{r["label"]: str(outdir / f"{r['label']}_rpoB.pdb")
               for r in mapping["mutations"]},
        },
    }
    (outdir / "models.json").write_text(json.dumps(manifest, indent=2) + "\n",
                                        encoding="utf-8")
    print(f"\nWrote {len(manifest['models'])} models and models.json to {outdir}")
    print(
        "\nThese are rotamer-substituted models, not energy-minimised ones. "
        "Minimise before quantitative docking and say which protocol was used."
    )
    return 0


def _entrypoint() -> None:
    """Run the build.

    PyMOL executes a script with ``__name__`` bound to its own namespace
    rather than ``"__main__"``, so an ``if __name__ == "__main__"`` guard
    silently does nothing and the script exits 0 having built no models.
    The guard is therefore deliberately absent.
    """
    # PyMOL rewrites sys.argv to [script_path, *args_after_--], so the
    # separator itself is already gone by the time the script runs.
    argv = list(sys.argv)
    if "--" in argv:
        argv = argv[argv.index("--") + 1:]
    elif argv and argv[0].endswith(".py"):
        argv = argv[1:]
    try:
        code = main(argv)
    except Exception as error:  # noqa: BLE001 - surface any failure as an exit code
        print(f"ERROR: {error}", file=sys.stderr, flush=True)
        code = 2
    sys.stdout.flush()
    sys.stderr.flush()
    if os.environ.get("RPOB_NO_QUIT") != "1":
        cmd.quit(code)
    if code:
        raise SystemExit(code)


_entrypoint()
