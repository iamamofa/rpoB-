"""Distance, contact and RMSD measurements on rpoB models.

Contact criteria follow conventions that are standard in structure-based drug
resistance work and are stated explicitly so a reader can reproduce or dispute
them:

hydrogen bond
    donor/acceptor heavy atoms (N, O, S) within ``HBOND_CUTOFF`` (3.5 A).  No
    angular term is applied because most deposited structures and all docking
    outputs here lack reliable hydrogen positions; the count is therefore an
    upper bound on true hydrogen bonds and is reported as such.

hydrophobic contact
    carbon atoms of an apolar residue within ``HYDROPHOBIC_CUTOFF`` (4.0 A) of
    a ligand carbon, counted once per residue rather than once per atom pair so
    the number is not inflated by large side chains.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Iterable, Sequence

import numpy as np

from .structure import HYDROPHOBIC_RESIDUES, THREE_TO_ONE, Atom, Structure

__all__ = [
    "HBOND_CUTOFF",
    "HYDROPHOBIC_CUTOFF",
    "POCKET_CUTOFF",
    "Clash",
    "ContactSummary",
    "ResidueDistance",
    "bounding_box",
    "contact_summary",
    "min_distance",
    "pocket_residues",
    "residue_distances",
    "rmsd_between",
    "steric_clashes",
    "vdw_radius",
]

HBOND_CUTOFF = 3.5          # angstrom, heavy-atom donor/acceptor separation
HYDROPHOBIC_CUTOFF = 4.0    # angstrom, apolar carbon-carbon separation
POCKET_CUTOFF = 5.0         # angstrom, residue counted as lining the pocket

POLAR_ELEMENTS = frozenset({"N", "O", "S"})

# Bondi van der Waals radii (angstrom), for steric-overlap detection.
VDW_RADII = {
    "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "H": 1.20,
    "MG": 1.73, "ZN": 1.39, "MN": 1.73, "FE": 1.56, "CA": 2.31,
}
DEFAULT_VDW = 1.70

# Two non-bonded heavy atoms overlapping by more than this are clashing.
# 0.4 A is the MolProbity convention for a serious steric overlap.
CLASH_TOLERANCE = 0.4


@dataclass(frozen=True, slots=True)
class ResidueDistance:
    """Distances from one residue to a ligand, in several conventions."""

    label: str
    literature_position: int
    structure_position: int
    residue: str
    ca_to_centroid: float
    ca_to_nearest_ligand_atom: float
    nearest_heavy_atom: float
    in_pocket: bool

    def as_dict(self) -> dict:
        return asdict(self)


@dataclass(frozen=True, slots=True)
class ContactSummary:
    """Counts of stabilising ligand-protein interactions for one model."""

    label: str
    hydrogen_bonds: int
    hydrophobic_contacts: int
    pocket_residues: int
    buried_ligand_atoms: int
    steric_clashes: int = 0
    worst_overlap_a: float = 0.0
    clash_detail: str = ""

    @property
    def total_interactions(self) -> int:
        return self.hydrogen_bonds + self.hydrophobic_contacts

    def as_dict(self) -> dict:
        data = asdict(self)
        data["total_interactions"] = self.total_interactions
        return data


@dataclass(frozen=True, slots=True)
class Clash:
    """One sterically overlapping protein-ligand atom pair."""

    chain: str
    resseq: int
    resname: str
    atom: str
    ligand_atom: str
    distance: float
    overlap: float

    def describe(self) -> str:
        return (
            f"{self.resname}{self.resseq}.{self.atom} - "
            f"{self.ligand_atom} {self.distance:.2f} A "
            f"(overlap {self.overlap:.2f} A)"
        )


def vdw_radius(element: str) -> float:
    return VDW_RADII.get(element.upper(), DEFAULT_VDW)


def steric_clashes(
    protein: Sequence[Atom],
    ligand: Sequence[Atom],
    *,
    tolerance: float = CLASH_TOLERANCE,
) -> list[Clash]:
    """Protein-ligand heavy-atom pairs whose van der Waals spheres overlap.

    A substitution that places a larger side chain against a bound drug does
    not merely "reduce stabilising contacts": it can make the crystallographic
    pose sterically impossible.  That is a different, stronger mechanistic
    claim than a change in contact counts, and it is what this function
    detects.
    """
    lig = [a for a in ligand if not a.is_hydrogen]
    pro = [a for a in protein if not a.is_hydrogen]
    if not lig or not pro:
        return []

    lig_xyz = np.array([(a.x, a.y, a.z) for a in lig])
    lig_radii = np.array([vdw_radius(a.element) for a in lig])

    lig_polar = np.array([a.element in POLAR_ELEMENTS for a in lig])

    found: list[Clash] = []
    for atom in pro:
        distances = np.linalg.norm(lig_xyz - atom.coord, axis=1)
        limits = vdw_radius(atom.element) + lig_radii - tolerance
        hits = np.flatnonzero(distances < limits)
        for index in hits:
            # A short contact between two polar atoms is a hydrogen bond, not
            # a clash: N/O/S pairs routinely sit 2.6-3.0 A apart, well inside
            # the sum of their van der Waals radii. Counting those as steric
            # overlap would flag every hydrogen bond in the pocket, including
            # the canonical S450-rifampicin bond, as a clash.
            if atom.element in POLAR_ELEMENTS and lig_polar[index]:
                continue
            found.append(
                Clash(
                    chain=atom.chain,
                    resseq=atom.resseq,
                    resname=atom.resname,
                    atom=atom.name,
                    ligand_atom=lig[index].name,
                    distance=float(distances[index]),
                    overlap=float(limits[index] + tolerance - distances[index]),
                )
            )
    return sorted(found, key=lambda c: -c.overlap)


def _coords(atoms: Sequence[Atom]) -> np.ndarray:
    if not atoms:
        return np.empty((0, 3), dtype=float)
    return np.array([(a.x, a.y, a.z) for a in atoms], dtype=float)


def min_distance(a: Sequence[Atom], b: Sequence[Atom]) -> float:
    """Minimum heavy-atom separation between two atom groups."""
    xa, xb = _coords(a), _coords(b)
    if xa.size == 0 or xb.size == 0:
        return float("nan")
    return float(np.min(np.linalg.norm(xa[:, None, :] - xb[None, :, :], axis=2)))


def bounding_box(
    atoms: Sequence[Atom], padding: float = 8.0
) -> tuple[tuple[float, float, float], tuple[float, float, float]]:
    """Return (center, size) of a padded axis-aligned box around `atoms`.

    Used to derive a docking search box from the crystallographic ligand so
    that the box is a documented consequence of the structure rather than an
    unexplained set of coordinates.
    """
    xyz = _coords(atoms)
    if xyz.size == 0:
        raise ValueError("Cannot build a box from an empty atom selection")
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    center = (lo + hi) / 2.0
    size = (hi - lo) + 2.0 * padding
    return tuple(round(float(v), 3) for v in center), tuple(round(float(v), 3) for v in size)


def ligand_atoms(
    structure: Structure, ligand_resname: str, *, chain: str | None = None
) -> list[Atom]:
    """Heavy atoms of the named ligand component."""
    atoms = [
        atom
        for atom in structure.select(
            resname=ligand_resname, heavy_only=True, exclude_water=True
        )
        if chain is None or atom.chain == chain
    ]
    if not atoms:
        raise ValueError(
            f"Ligand {ligand_resname!r} not found in structure. "
            "Do not fall back to selecting every HETATM: ions such as MG and "
            "ZN would be pooled into the ligand and displace its centroid."
        )
    return atoms


def residue_distances(
    structure: Structure,
    chain: str,
    sites: Iterable[tuple[str, int, int]],
    ligand: Sequence[Atom],
    *,
    pocket_cutoff: float = POCKET_CUTOFF,
) -> list[ResidueDistance]:
    """Measure each site against the ligand.

    `sites` yields ``(label, literature_position, structure_position)``.
    """
    lig_xyz = _coords(ligand)
    centroid = lig_xyz.mean(axis=0)

    out: list[ResidueDistance] = []
    for label, lit_pos, struct_pos in sites:
        residue = structure.select(
            chain=chain, resseq=struct_pos, heavy_only=True, polymer=True
        )
        if not residue:
            raise ValueError(
                f"No atoms for {label} at {chain}:{struct_pos}; the residue is "
                "unobserved in this structure."
            )
        ca = [atom for atom in residue if atom.name == "CA"]
        ca_xyz = _coords(ca)
        res_xyz = _coords(residue)
        nearest = float(
            np.min(np.linalg.norm(lig_xyz[:, None, :] - res_xyz[None, :, :], axis=2))
        )
        out.append(
            ResidueDistance(
                label=label,
                literature_position=lit_pos,
                structure_position=struct_pos,
                residue=residue[0].resname,
                ca_to_centroid=(
                    float(np.linalg.norm(ca_xyz[0] - centroid)) if ca_xyz.size else float("nan")
                ),
                ca_to_nearest_ligand_atom=(
                    float(np.min(np.linalg.norm(lig_xyz - ca_xyz[0], axis=1)))
                    if ca_xyz.size
                    else float("nan")
                ),
                nearest_heavy_atom=nearest,
                in_pocket=nearest <= pocket_cutoff,
            )
        )
    return out


def pocket_residues(
    structure: Structure,
    ligand: Sequence[Atom],
    *,
    chain: str | None = None,
    cutoff: float = POCKET_CUTOFF,
) -> list[tuple[str, int, str]]:
    """Residues with any heavy atom within `cutoff` of the ligand."""
    lig_xyz = _coords(ligand)
    ligand_ids = {id(a) for a in ligand}
    found: dict[tuple[str, int], str] = {}
    for atom in structure.select(polymer=True, heavy_only=True, exclude_water=True):
        if id(atom) in ligand_ids:
            continue
        if chain is not None and atom.chain != chain:
            continue
        d = np.min(np.linalg.norm(lig_xyz - atom.coord, axis=1))
        if d <= cutoff:
            found.setdefault((atom.chain, atom.resseq), atom.resname)
    return sorted((c, r, n) for (c, r), n in found.items())


def contact_summary(
    structure: Structure,
    ligand: Sequence[Atom],
    *,
    label: str,
    chain: str | None = None,
    hbond_cutoff: float = HBOND_CUTOFF,
    hydrophobic_cutoff: float = HYDROPHOBIC_CUTOFF,
) -> ContactSummary:
    """Count hydrogen bonds and hydrophobic contacts to the ligand."""
    ligand_ids = {id(a) for a in ligand}
    lig_polar = _coords([a for a in ligand if a.element in POLAR_ELEMENTS])
    lig_carbon = _coords([a for a in ligand if a.element == "C"])
    lig_all = _coords(ligand)

    hbond_pairs: set[tuple[str, int, str]] = set()
    hydrophobic_res: set[tuple[str, int]] = set()

    for atom in structure.select(polymer=True, heavy_only=True, exclude_water=True):
        if id(atom) in ligand_ids:
            continue
        if chain is not None and atom.chain != chain:
            continue
        if atom.element in POLAR_ELEMENTS and lig_polar.size:
            if np.min(np.linalg.norm(lig_polar - atom.coord, axis=1)) <= hbond_cutoff:
                hbond_pairs.add((atom.chain, atom.resseq, atom.name))
        if (
            atom.element == "C"
            and lig_carbon.size
            and atom.resname in HYDROPHOBIC_RESIDUES
            and atom.name not in ("C", "N", "O")  # exclude main-chain carbonyl carbon
        ):
            if np.min(np.linalg.norm(lig_carbon - atom.coord, axis=1)) <= hydrophobic_cutoff:
                hydrophobic_res.add((atom.chain, atom.resseq))

    buried = 0
    if lig_all.size:
        env = _coords(
            [
                a
                for a in structure.select(polymer=True, heavy_only=True)
                if id(a) not in ligand_ids and (chain is None or a.chain == chain)
            ]
        )
        if env.size:
            d = np.linalg.norm(lig_all[:, None, :] - env[None, :, :], axis=2)
            buried = int(np.sum(d.min(axis=1) <= 4.5))

    protein = [
        a
        for a in structure.select(polymer=True, heavy_only=True, exclude_water=True)
        if id(a) not in ligand_ids and (chain is None or a.chain == chain)
    ]
    clashes = steric_clashes(protein, ligand)

    return ContactSummary(
        label=label,
        hydrogen_bonds=len(hbond_pairs),
        hydrophobic_contacts=len(hydrophobic_res),
        pocket_residues=len(pocket_residues(structure, ligand, chain=chain)),
        buried_ligand_atoms=buried,
        steric_clashes=len(clashes),
        worst_overlap_a=round(clashes[0].overlap, 3) if clashes else 0.0,
        clash_detail="; ".join(c.describe() for c in clashes[:4]),
    )


# --------------------------------------------------------------------------- #
# Superposition / RMSD
# --------------------------------------------------------------------------- #

def _kabsch(mobile: np.ndarray, target: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Optimal rotation+translation taking `mobile` onto `target`."""
    mc, tc = mobile.mean(axis=0), target.mean(axis=0)
    covariance = (mobile - mc).T @ (target - tc)
    u, _, vt = np.linalg.svd(covariance)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    correction = np.diag([1.0, 1.0, d])
    rotation = vt.T @ correction @ u.T
    return rotation, tc - rotation @ mc


def _ca_map(structure: Structure, chain: str) -> dict[int, np.ndarray]:
    return {
        atom.resseq: atom.coord
        for atom in structure.select(chain=chain, name="CA", polymer=True)
        if not atom.icode
    }


def rmsd_between(
    reference: Structure,
    mobile: Structure,
    *,
    chain: str,
    superpose_on: Sequence[int] | None = None,
    measure_on: Sequence[int] | None = None,
) -> tuple[float, int]:
    """CA RMSD after optimal superposition.

    Parameters
    ----------
    superpose_on:
        Author-numbered residues used to fit.  ``None`` fits on all shared CA
        atoms.
    measure_on:
        Author-numbered residues the RMSD is reported over.  ``None`` reports
        over the superposition set.  Supplying a different set here is what
        distinguishes "whole-protein", "binding-pocket" and "local mutation
        site" RMSD: all three are measured after the *same* global fit, so the
        numbers are comparable.
    """
    ref_ca, mob_ca = _ca_map(reference, chain), _ca_map(mobile, chain)
    shared = sorted(set(ref_ca) & set(mob_ca))
    if len(shared) < 3:
        raise ValueError(
            f"Only {len(shared)} shared CA atoms in chain {chain}; cannot superpose."
        )

    fit = [p for p in (superpose_on or shared) if p in ref_ca and p in mob_ca]
    if len(fit) < 3:
        raise ValueError("Superposition set has fewer than 3 shared CA atoms")

    rotation, translation = _kabsch(
        np.array([mob_ca[p] for p in fit]), np.array([ref_ca[p] for p in fit])
    )

    report = [p for p in (measure_on if measure_on is not None else fit)
              if p in ref_ca and p in mob_ca]
    if not report:
        raise ValueError("Measurement set is empty after intersecting both models")

    moved = np.array([rotation @ mob_ca[p] + translation for p in report])
    target = np.array([ref_ca[p] for p in report])
    rmsd = float(np.sqrt(np.mean(np.sum((moved - target) ** 2, axis=1))))
    return rmsd, len(report)
