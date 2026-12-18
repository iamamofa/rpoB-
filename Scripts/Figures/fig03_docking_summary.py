#!/usr/bin/env python3
"""Figure 3: docking scores (A) and stabilising interactions (B).

    python Scripts/Figures/fig03_docking_summary.py \
        --docking results/docking --structural results/structural

Panel A reads docking_summary.csv, panel B reads contact_counts.csv.  Either
may be absent; the figure then draws only the panel it has data for rather
than inventing numbers.

Honesty features the original panel lacked
------------------------------------------
* a shaded band marks the +/-0.5 kcal/mol region in which Vina cannot
  distinguish two receptors, so a reader can see at a glance whether a
  reported gap is meaningful;
* error bars appear whenever replicate runs exist;
* the y-axis is not truncated, because a truncated axis exaggerates small
  score differences.
"""

from __future__ import annotations

import argparse
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

from rpoblib.theme import (  # noqa: E402
    GROUP_COLORS,
    INTERACTION_COLORS,
    apply_theme,
    group_color,
    save_figure,
)

VINA_NOISE_KCAL = 0.5


def read_table(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def to_float(value, default=None):
    try:
        return float(value)
    except (TypeError, ValueError):
        return default


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--docking", type=Path, default=None,
                        help="Directory containing docking_summary.csv")
    parser.add_argument("--structural", type=Path, default=None,
                        help="Directory containing contact_counts.csv")
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--stem", default="fig03_docking_summary")
    parser.add_argument("--order", default="WT,I491F,V170F")
    args = parser.parse_args()

    try:
        docking = read_table(args.docking / "docking_summary.csv") if args.docking else []
        contacts = read_table(args.structural / "contact_counts.csv") if args.structural else []
        if not docking and not contacts:
            raise FileNotFoundError(
                "Neither docking_summary.csv nor contact_counts.csv was found. "
                "Run Scripts/Docking/run_vina.py and/or "
                "Scripts/Structural/measure_contacts.py first."
            )

        preferred = [g.strip() for g in args.order.split(",") if g.strip()]

        def ordered(rows: list[dict], key: str) -> list[dict]:
            known = [r for g in preferred for r in rows if r.get(key) == g]
            rest = [r for r in rows if r.get(key) not in preferred]
            return known + rest

        docking = ordered(docking, "model")
        contacts = ordered(contacts, "label")

        apply_theme()
        import matplotlib.pyplot as plt
        import numpy as np

        n_panels = int(bool(docking)) + int(bool(contacts))
        figure, axes = plt.subplots(
            1, n_panels, figsize=(6.4 * n_panels, 5.0), squeeze=False
        )
        axes = list(axes[0])
        # Only letter the panels when there is more than one; a lone panel
        # labelled "A" reads as if a missing panel B were expected.
        panel_letters = iter("AB" if n_panels > 1 else [None])

        # ---------------- Panel A: docking scores ---------------------- #
        if docking:
            axis = axes.pop(0)
            labels = [r["model"] for r in docking]
            values = [to_float(r.get("mean_best_score_kcal_mol"))
                      or to_float(r.get("best_score_kcal_mol"), 0.0)
                      for r in docking]
            errors = [to_float(r.get("sd_kcal_mol"), 0.0) or 0.0 for r in docking]
            colors = [group_color(label) for label in labels]

            reference = None
            for row, value in zip(docking, values):
                if row["model"] == "WT":
                    reference = value

            if reference is not None:
                axis.axhspan(
                    reference - VINA_NOISE_KCAL, reference + VINA_NOISE_KCAL,
                    color="#9A9A9A", alpha=0.16, zorder=0,
                )
                axis.axhline(reference, color="#5A5A5A", linestyle=":", linewidth=1.1,
                             zorder=1)

            bars = axis.bar(
                labels, values, color=colors, width=0.6, zorder=2,
                yerr=errors if any(errors) else None,
                capsize=5, error_kw={"ecolor": "#3A3A3A", "elinewidth": 1.2},
            )
            for bar, value in zip(bars, values):
                axis.annotate(
                    f"{value:.1f}",
                    xy=(bar.get_x() + bar.get_width() / 2, value),
                    xytext=(0, -16), textcoords="offset points",
                    ha="center", va="top", fontsize=10, fontweight="bold",
                    color="white",
                )

            axis.set_ylabel("Vina docking score (kcal/mol)")
            axis.set_title("Rifampicin docking score", pad=10)
            axis.set_ylim(min(values) * 1.16, 0)
            axis.grid(axis="x", visible=False)
            for tick, label in zip(axis.get_xticklabels(), labels):
                tick.set_fontweight("bold")
                tick.set_color(GROUP_COLORS.get(label, "#1A1A1A"))
            axis.text(
                0.5, -0.155,
                "More negative = stronger predicted binding.\n"
                f"Shaded band: ±{VINA_NOISE_KCAL:g} kcal/mol around WT, within "
                "which\nVina cannot distinguish two receptors.",
                transform=axis.transAxes, ha="center", va="top",
                fontsize=7.5, color="#5A5A5A", linespacing=1.5,
            )
            letter = next(panel_letters, None)
            if letter:
                axis.annotate(
                    letter, xy=(-0.14, 1.06), xycoords="axes fraction",
                    fontsize=15, fontweight="bold",
                )

        # ---------------- Panel B: stabilising interactions ------------ #
        if contacts:
            axis = axes.pop(0)
            labels = [r["label"] for r in contacts]
            hbonds = [int(to_float(r.get("hydrogen_bonds"), 0) or 0) for r in contacts]
            phobic = [int(to_float(r.get("hydrophobic_contacts"), 0) or 0) for r in contacts]

            positions = np.arange(len(labels), dtype=float)
            width = 0.38
            axis.bar(positions - width / 2, hbonds, width,
                     label="Hydrogen bonds", color=INTERACTION_COLORS["hydrogen_bonds"],
                     zorder=2)
            axis.bar(positions + width / 2, phobic, width,
                     label="Hydrophobic contacts",
                     color=INTERACTION_COLORS["hydrophobic_contacts"], zorder=2)

            for x, value in zip(positions - width / 2, hbonds):
                axis.text(x, value + 0.12, str(value), ha="center", va="bottom",
                          fontsize=9, fontweight="bold")
            for x, value in zip(positions + width / 2, phobic):
                axis.text(x, value + 0.12, str(value), ha="center", va="bottom",
                          fontsize=9, fontweight="bold")

            axis.set_xticks(positions)
            axis.set_xticklabels(labels, fontweight="bold")
            for tick, label in zip(axis.get_xticklabels(), labels):
                tick.set_color(GROUP_COLORS.get(label, "#1A1A1A"))
            axis.set_ylabel("Number of interactions")
            axis.set_title("Stabilising contacts with rifampicin", pad=10)
            axis.set_ylim(0, max(hbonds + phobic + [1]) * 1.42)

            # Mark receptors whose side chain sterically overlaps the ligand.
            # A clash is a stronger result than a contact-count change and
            # would otherwise be invisible in this panel.
            for x, row in zip(positions, contacts):
                n_clash = int(to_float(row.get("steric_clashes"), 0) or 0)
                if n_clash:
                    overlap = to_float(row.get("worst_overlap_a"), 0.0) or 0.0
                    top = max(
                        int(to_float(row.get("hydrogen_bonds"), 0) or 0),
                        int(to_float(row.get("hydrophobic_contacts"), 0) or 0),
                    )
                    axis.annotate(
                        f"steric clash\n{overlap:.2f} Å overlap",
                        xy=(x, top + 0.3), ha="center", va="bottom",
                        fontsize=7.6, fontweight="bold", color="#C1352B",
                        linespacing=1.3,
                    )
            axis.legend(loc="upper left", ncol=1)
            axis.grid(axis="x", visible=False)
            axis.text(
                0.5, -0.155,
                "Hydrogen bonds: donor/acceptor heavy atoms ≤ 3.5 Å, no angular\n"
                "term, so an upper bound. Hydrophobic contacts: apolar residues\n"
                "with carbon ≤ 4.0 Å of a ligand carbon, counted once per residue.",
                transform=axis.transAxes, ha="center", va="top",
                fontsize=7.5, color="#5A5A5A", linespacing=1.5,
            )
            letter = next(panel_letters, None)
            if letter:
                axis.annotate(
                    letter, xy=(-0.14, 1.06), xycoords="axes fraction",
                    fontsize=15, fontweight="bold",
                )

        figure.tight_layout()
        written = save_figure(figure, args.outdir, args.stem)
        plt.close(figure)
        for path in written:
            print(f"Wrote {path}")

    except (OSError, ValueError, KeyError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2
    except ImportError as error:
        print(f"ERROR: matplotlib is required: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
