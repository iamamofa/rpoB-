#!/usr/bin/env python3
"""Render the structural figure panels in PyMOL.

    pymol -cq Scripts/Figures/render_structures.py -- --panels all

Panels
------
``context``    Figure 7/8: V170 and I491 mapped onto rpoB with the RRDR and
               rifampicin highlighted.
``pockets``    Figure 5: WT, I491F and V170F binding pockets side by side.
``alignment``  Figure 6: mutant models superposed on wild type.

All panels read results/structural/residue_mapping.json, so every residue
drawn is one whose identity was verified against the reference sequence.  Run
Scripts/Structural/map_residues.py first.

The renders use a white background and a restrained palette. The original
black-background rainbow spectrum looked striking but conveyed nothing: a
colour ramp along residue index tells a reader where a residue sits in the
sequence, which is not the question any of these panels is answering.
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
        "ERROR: run inside PyMOL:\n"
        "  pymol -cq Scripts/Figures/render_structures.py -- --panels all\n"
    )
    raise SystemExit(2)


def find_project_root() -> Path:
    """Locate the repository root (PyMOL rebinds __file__ to its own package)."""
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
        "Could not locate the project root. Run from the repository or set RPOB_ROOT."
    )


PROJECT_ROOT = find_project_root()
sys.path.insert(0, str(PROJECT_ROOT))

from rpoblib.config import load_config  # noqa: E402

COLORS = {
    "protein": "grey80",
    "rrdr": "slate",
    "ligand": "orange",
    "V170F": "tv_orange",
    "I491F": "marine",
    "wt_ref": "grey60",
}


def setup_scene() -> None:
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("antialias", 2)
    cmd.set("ray_shadows", 0)
    cmd.set("ray_trace_mode", 0)
    cmd.set("specular", 0.18)
    cmd.set("ambient", 0.28)
    cmd.set("direct", 0.75)
    cmd.set("cartoon_fancy_helices", 1)
    cmd.set("cartoon_smooth_loops", 1)
    cmd.set("cartoon_transparency", 0.0)
    cmd.set("surface_quality", 1)
    cmd.set("transparency_mode", 2)
    cmd.set("label_size", 18)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("float_labels", 1)
    cmd.set("depth_cue", 0)
    cmd.set("orthoscopic", 1)


def render(path: Path, width: int = 2400, height: int = 1800) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    cmd.set("ray_trace_frames", 0)
    cmd.png(str(path), width=width, height=height, dpi=600, ray=1)
    print(f"  wrote {path}")


def panel_context(mapping: dict, config, outdir: Path) -> None:
    """Mutation sites in the context of the RRDR and the drug."""
    chain = mapping["rpoB_chain"]
    structure = Path(mapping["structure"])
    if not structure.is_absolute():
        structure = config.root / structure

    cmd.reinitialize()
    setup_scene()
    cmd.load(str(structure), "complex")
    cmd.create("rpoB", f"complex and chain {chain} and polymer.protein")
    cmd.create("rif", f"complex and chain {chain} and resn {config.ligand_resname}")
    cmd.delete("complex")

    cmd.hide("everything", "all")
    cmd.show("cartoon", "rpoB")
    cmd.color(COLORS["protein"], "rpoB")

    rrdr_start, rrdr_end = mapping["rrdr"]["structure"]
    cmd.select("rrdr", f"rpoB and resi {rrdr_start}-{rrdr_end}")
    cmd.color(COLORS["rrdr"], "rrdr")
    cmd.show("cartoon", "rrdr")

    cmd.show("sticks", "rif")
    cmd.color(COLORS["ligand"], "rif and elem C")
    cmd.util.cnc("rif")
    cmd.set("stick_radius", 0.22, "rif")

    for record in mapping["mutations"]:
        label, position = record["label"], record["structure_position"]
        name = f"site_{label}"
        cmd.select(name, f"rpoB and resi {position}")
        cmd.show("spheres", f"{name} and not name N+C+O")
        cmd.color(COLORS.get(label, "red"), name)
        cmd.set("sphere_scale", 0.42, name)
        cmd.label(
            f"{name} and name CA",
            f'"{record["wild_type"]}{record["literature_position"]}"',
        )

    # Whole-subunit view: the point of this panel is where the two sites sit
    # in rpoB relative to the RRDR and the drug, so it must show all of rpoB.
    cmd.show("surface", "rpoB")
    cmd.set("transparency", 0.88, "rpoB")
    cmd.set("sphere_scale", 0.9, "site_V170F")
    cmd.set("sphere_scale", 0.9, "site_I491F")
    cmd.show("spheres", "site_V170F or site_I491F")
    cmd.set("label_size", 26)
    # The two sites are ~10 A apart, so their labels collide at whole-subunit
    # zoom. Push them apart along opposite axes.
    cmd.set("label_position", (6, 5, 6), "site_I491F")
    cmd.set("label_position", (-7, -6, 6), "site_V170F")

    cmd.orient("rpoB")
    cmd.zoom("rpoB", 3)
    render(outdir / "fig07_structural_context.png", width=2400, height=2000)

    # Close-up: pocket only, no surface, sticks for the sites.
    cmd.hide("surface", "rpoB")
    cmd.hide("spheres", "all")
    cmd.set("sphere_scale", 0.42)
    cmd.show("sticks", "(site_V170F or site_I491F) and not name N+C+O")
    cmd.set("stick_radius", 0.26, "site_V170F or site_I491F")
    cmd.set("cartoon_transparency", 0.45, "rpoB")
    cmd.set("label_size", 20)
    cmd.orient("rif")
    cmd.zoom("rif or site_V170F or site_I491F", 4)
    render(outdir / "fig08_pocket_closeup.png", width=2200, height=1800)


def panel_pockets(mapping: dict, config, models_dir: Path, outdir: Path) -> None:
    """One panel per model showing the mutated residue against the ligand."""
    chain = mapping["rpoB_chain"]
    labels = ["WT"] + [r["label"] for r in mapping["mutations"]]
    sites = {r["label"]: r for r in mapping["mutations"]}

    for label in labels:
        path = models_dir / f"{label}_rpoB.pdb"
        if not path.is_file():
            print(f"  skipping {label}: {path.name} not found")
            continue

        cmd.reinitialize()
        setup_scene()
        cmd.load(str(path), "receptor")
        cmd.hide("everything", "all")
        cmd.show("cartoon", "receptor and polymer.protein")
        cmd.color(COLORS["protein"], "receptor")

        ligand_selection = f"receptor and resn {config.ligand_resname}"
        has_ligand = cmd.count_atoms(ligand_selection) > 0
        if has_ligand:
            cmd.show("sticks", ligand_selection)
            cmd.color(COLORS["ligand"], f"{ligand_selection} and elem C")
            cmd.util.cnc(ligand_selection)
            cmd.set("stick_radius", 0.20, ligand_selection)

        for site_label, record in sites.items():
            position = record["structure_position"]
            name = f"site_{site_label}"
            cmd.select(name, f"receptor and chain {chain} and resi {position}")
            cmd.show("sticks", f"{name} and not name N+C+O")
            colour = COLORS.get(site_label, "red")
            cmd.color("magenta" if site_label == label else colour, name)
            cmd.set("stick_radius", 0.24, name)
            residue = "PHE" if site_label == label else record["wild_type_three_letter"]
            cmd.label(
                f"{name} and name CA",
                f'"{residue.capitalize()}{record["literature_position"]}"',
            )

        anchor = ligand_selection if has_ligand else "site_" + list(sites)[0]
        cmd.orient(anchor)
        cmd.zoom(anchor, 6)
        render(outdir / f"fig05_pocket_{label}.png", width=1600, height=1600)


def panel_alignment(mapping: dict, models_dir: Path, outdir: Path) -> None:
    """Each mutant superposed on wild type."""
    wt_path = models_dir / "WT_rpoB.pdb"
    if not wt_path.is_file():
        print(f"  skipping alignment: {wt_path.name} not found")
        return

    for record in mapping["mutations"]:
        label = record["label"]
        path = models_dir / f"{label}_rpoB.pdb"
        if not path.is_file():
            continue

        cmd.reinitialize()
        setup_scene()
        cmd.load(str(wt_path), "WT")
        cmd.load(str(path), "MUT")
        rmsd = cmd.align("MUT", "WT")[0]

        cmd.hide("everything", "all")
        cmd.show("cartoon", "WT or MUT")
        cmd.color(COLORS["wt_ref"], "WT")
        cmd.color(COLORS.get(label, "marine"), "MUT")
        cmd.set("cartoon_transparency", 0.55, "WT")

        position = record["structure_position"]
        cmd.select("site", f"MUT and resi {position}")
        cmd.select("site_wt", f"WT and resi {position}")
        for name in ("site", "site_wt"):
            cmd.show("sticks", f"{name} and not name N+C+O")
            cmd.set("stick_radius", 0.24, name)
        cmd.color("magenta", "site")
        cmd.color("grey50", "site_wt")
        cmd.label("site and name CA",
                  f'"{label} (align RMSD {rmsd:.2f} A)"')

        cmd.orient("site or site_wt")
        cmd.zoom("site or site_wt", 8)
        render(outdir / f"fig06_alignment_{label}.png", width=1600, height=1600)
        print(f"    {label}: PyMOL align RMSD {rmsd:.3f} A")


def main(argv: list[str]) -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=None)
    parser.add_argument("--mapping", default=None)
    parser.add_argument("--models", default=None)
    parser.add_argument("--outdir", default=None)
    parser.add_argument("--panels", default="all",
                        help="Comma-separated: context, pockets, alignment, or all")
    args = parser.parse_args(argv)

    config = load_config(args.config)
    mapping_path = Path(args.mapping) if args.mapping else (
        config.root / "results" / "structural" / "residue_mapping.json"
    )
    if not mapping_path.is_file():
        raise FileNotFoundError(
            f"{mapping_path} not found. Run Scripts/Structural/map_residues.py first."
        )
    mapping = json.loads(mapping_path.read_text(encoding="utf-8"))

    models_dir = Path(args.models) if args.models else (
        config.root / "results" / "structures_withlig"
    )
    if not models_dir.is_dir():
        models_dir = config.root / "results" / "structures"
    outdir = Path(args.outdir) if args.outdir else (config.root / "results" / "figures")

    requested = (
        {"context", "pockets", "alignment"}
        if args.panels == "all"
        else {p.strip() for p in args.panels.split(",") if p.strip()}
    )
    unknown = requested - {"context", "pockets", "alignment"}
    if unknown:
        raise ValueError(f"Unknown panel(s): {sorted(unknown)}")

    print(f"Rendering {sorted(requested)} into {outdir}")
    if "context" in requested:
        panel_context(mapping, config, outdir)
    if "pockets" in requested:
        panel_pockets(mapping, config, models_dir, outdir)
    if "alignment" in requested:
        panel_alignment(mapping, models_dir, outdir)
    print("\nDone.")
    return 0


def _entrypoint() -> None:
    # PyMOL binds __name__ to its own namespace, so no __main__ guard here.
    argv = list(sys.argv)
    if "--" in argv:
        argv = argv[argv.index("--") + 1:]
    elif argv and argv[0].endswith(".py"):
        argv = argv[1:]
    try:
        code = main(argv)
    except Exception as error:  # noqa: BLE001
        print(f"ERROR: {error}", file=sys.stderr, flush=True)
        code = 2
    sys.stdout.flush()
    sys.stderr.flush()
    if os.environ.get("RPOB_NO_QUIT") != "1":
        cmd.quit(code)
    if code:
        raise SystemExit(code)


_entrypoint()
