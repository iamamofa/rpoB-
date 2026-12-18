"""Dependency-light readers for mmCIF and legacy PDB coordinate files.

The project's conda environment carries gemmi/Biopython/PyMOL, but the
numbering and geometry checks in this toolkit are the parts most likely to be
re-run on a bare machine (CI, a reviewer's laptop, a cluster login node).  They
are therefore implemented against the standard library plus NumPy only.

Only what the analysis needs is parsed: atom name, residue name, author chain,
author sequence id, insertion code, element and coordinates.
"""

from __future__ import annotations

from dataclasses import dataclass
import gzip
from pathlib import Path
from typing import Iterable, Iterator, Sequence

import numpy as np

__all__ = [
    "Atom",
    "Structure",
    "read_structure",
    "read_poses",
    "THREE_TO_ONE",
    "WATER_NAMES",
]

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    # Common modified residues that should still count as backbone positions.
    "MSE": "M", "SEC": "U", "PYL": "O", "HSD": "H", "HSE": "H", "HSP": "H",
}

WATER_NAMES = frozenset({"HOH", "DOD", "WAT", "H2O"})

# Residues treated as apolar for the hydrophobic-contact criterion.
HYDROPHOBIC_RESIDUES = frozenset(
    {"ALA", "VAL", "LEU", "ILE", "MET", "PHE", "TRP", "PRO", "CYS", "TYR"}
)


@dataclass(frozen=True, slots=True)
class Atom:
    """A single parsed coordinate record."""

    group: str           # "ATOM" or "HETATM"
    name: str            # atom name, e.g. "CA"
    altloc: str
    resname: str         # three-letter residue/component name
    chain: str           # author chain id
    resseq: int          # author sequence id
    icode: str           # insertion code ("" when absent)
    element: str
    x: float
    y: float
    z: float

    @property
    def coord(self) -> np.ndarray:
        return np.array((self.x, self.y, self.z), dtype=float)

    @property
    def residue_key(self) -> tuple[str, int, str]:
        return (self.chain, self.resseq, self.icode)

    @property
    def is_water(self) -> bool:
        return self.resname in WATER_NAMES

    @property
    def is_hydrogen(self) -> bool:
        return self.element == "H" or self.element == "D"


class Structure:
    """An immutable collection of atoms with a few convenience selectors."""

    def __init__(self, atoms: Sequence[Atom], source: Path | None = None) -> None:
        self._atoms = tuple(atoms)
        self.source = source

    def __len__(self) -> int:
        return len(self._atoms)

    def __iter__(self) -> Iterator[Atom]:
        return iter(self._atoms)

    @property
    def atoms(self) -> tuple[Atom, ...]:
        return self._atoms

    def select(
        self,
        *,
        chain: str | None = None,
        group: str | None = None,
        resname: str | Iterable[str] | None = None,
        resseq: int | None = None,
        name: str | None = None,
        polymer: bool | None = None,
        heavy_only: bool = False,
        exclude_water: bool = False,
    ) -> list[Atom]:
        """Return atoms matching every supplied criterion."""
        if isinstance(resname, str):
            resname = {resname}
        elif resname is not None:
            resname = set(resname)

        out = []
        for atom in self._atoms:
            if chain is not None and atom.chain != chain:
                continue
            if group is not None and atom.group != group:
                continue
            if resname is not None and atom.resname not in resname:
                continue
            if resseq is not None and atom.resseq != resseq:
                continue
            if name is not None and atom.name != name:
                continue
            if polymer is not None:
                is_polymer = atom.resname in THREE_TO_ONE
                if is_polymer is not polymer:
                    continue
            if heavy_only and atom.is_hydrogen:
                continue
            if exclude_water and atom.is_water:
                continue
            out.append(atom)
        return out

    def chains(self) -> list[str]:
        seen: dict[str, None] = {}
        for atom in self._atoms:
            seen.setdefault(atom.chain, None)
        return list(seen)

    def chain_atom_counts(self) -> dict[str, int]:
        counts: dict[str, int] = {}
        for atom in self._atoms:
            counts[atom.chain] = counts.get(atom.chain, 0) + 1
        return counts

    def polymer_sequence(self, chain: str) -> tuple[list[int], str]:
        """Return (author sequence ids, one-letter sequence) for a chain.

        Only standard/modified amino acids are reported, one entry per residue,
        ordered by author numbering.  Insertion codes are skipped: a structure
        that needs them for the rpoB chain would invalidate the integer
        numbering assumption and should be flagged rather than silently mapped.
        """
        residues: dict[int, str] = {}
        insertion_codes: set[int] = set()
        for atom in self._atoms:
            if atom.group != "ATOM" and atom.resname not in THREE_TO_ONE:
                continue
            if atom.chain != chain:
                continue
            one = THREE_TO_ONE.get(atom.resname)
            if one is None:
                continue
            if atom.icode:
                insertion_codes.add(atom.resseq)
                continue
            residues[atom.resseq] = one
        if insertion_codes:
            raise ValueError(
                f"Chain {chain} uses insertion codes at author positions "
                f"{sorted(insertion_codes)}; integer residue mapping is unsafe. "
                "Renumber the structure before mapping."
            )
        order = sorted(residues)
        return order, "".join(residues[p] for p in order)

    def residue_name(self, chain: str, resseq: int) -> str | None:
        for atom in self._atoms:
            if atom.chain == chain and atom.resseq == resseq and not atom.icode:
                return atom.resname
        return None

    def coordinates(self, atoms: Sequence[Atom]) -> np.ndarray:
        if not atoms:
            return np.empty((0, 3), dtype=float)
        return np.array([(a.x, a.y, a.z) for a in atoms], dtype=float)


# --------------------------------------------------------------------------- #
# Parsing
# --------------------------------------------------------------------------- #

def _open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open("r", encoding="utf-8", errors="replace")


# AutoDock atom types -> chemical element.  PDBQT stores the AutoDock type in
# the columns a PDB file uses for the element, so "OA" (acceptor oxygen) and
# "HD" (polar hydrogen) must be translated or every oxygen is read as a
# nonexistent element and drops out of the hydrogen-bond criterion.
AUTODOCK_TYPE_TO_ELEMENT = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "O": "O", "OA": "O",
    "OS": "O", "S": "S", "SA": "S", "H": "H", "HD": "H", "HS": "H", "P": "P",
    "F": "F", "CL": "CL", "BR": "BR", "I": "I", "MG": "MG", "MN": "MN",
    "ZN": "ZN", "CA": "CA", "FE": "FE", "CU": "CU", "SI": "SI", "G": "C",
}


def _parse_pdb(handle, *, pdbqt: bool = False) -> list[Atom]:
    atoms: list[Atom] = []
    for line in handle:
        if not line.startswith(("ATOM  ", "HETATM")):
            if line.startswith("ENDMDL"):
                break  # first model only
            continue
        try:
            element = line[76:78].strip().upper()
            if pdbqt and element:
                element = AUTODOCK_TYPE_TO_ELEMENT.get(element, element[:1])
            if not element:
                # Fall back to the first alphabetic character of the atom name.
                element = line[12:16].strip().lstrip("0123456789")[:1].upper()
            atoms.append(
                Atom(
                    group="ATOM" if line.startswith("ATOM") else "HETATM",
                    name=line[12:16].strip(),
                    altloc=line[16].strip(),
                    resname=line[17:20].strip().upper(),
                    chain=line[21].strip() or " ",
                    resseq=int(line[22:26]),
                    icode=line[26].strip(),
                    element=element,
                    x=float(line[30:38]),
                    y=float(line[38:46]),
                    z=float(line[46:54]),
                )
            )
        except (ValueError, IndexError):
            continue
    return atoms


def _cif_tokens(line: str) -> list[str]:
    """Split one mmCIF data line, honouring single/double quoted tokens."""
    tokens: list[str] = []
    i, n = 0, len(line)
    while i < n:
        ch = line[i]
        if ch in " \t":
            i += 1
            continue
        if ch in "'\"":
            quote = ch
            i += 1
            start = i
            while i < n:
                if line[i] == quote and (i + 1 >= n or line[i + 1] in " \t"):
                    break
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] not in " \t":
                i += 1
            tokens.append(line[start:i])
    return tokens


def _parse_cif(handle) -> list[Atom]:
    lines = handle.read().splitlines()
    header: list[str] | None = None
    start = -1
    for i, line in enumerate(lines):
        if line.strip() == "loop_":
            j = i + 1
            cols = []
            while j < len(lines) and lines[j].strip().startswith("_atom_site."):
                cols.append(lines[j].strip().split(".", 1)[1])
                j += 1
            if cols:
                header, start = cols, j
                break
    if header is None:
        raise ValueError("No _atom_site loop found; file is not a coordinate mmCIF")

    idx = {name: pos for pos, name in enumerate(header)}
    required = ("group_PDB", "label_atom_id", "label_comp_id", "Cartn_x", "Cartn_y", "Cartn_z")
    missing = [key for key in required if key not in idx]
    if missing:
        raise ValueError(f"mmCIF _atom_site loop is missing columns: {missing}")

    chain_key = "auth_asym_id" if "auth_asym_id" in idx else "label_asym_id"
    seq_key = "auth_seq_id" if "auth_seq_id" in idx else "label_seq_id"
    comp_key = "auth_comp_id" if "auth_comp_id" in idx else "label_comp_id"
    name_key = "auth_atom_id" if "auth_atom_id" in idx else "label_atom_id"

    atoms: list[Atom] = []
    first_model: str | None = None
    for line in lines[start:]:
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            break
        if stripped.startswith("_") or stripped == "loop_":
            break
        fields = _cif_tokens(line)
        if len(fields) < len(header):
            continue
        if "pdbx_PDB_model_num" in idx:
            model = fields[idx["pdbx_PDB_model_num"]]
            if first_model is None:
                first_model = model
            elif model != first_model:
                break
        try:
            resseq = int(fields[idx[seq_key]])
        except ValueError:
            continue
        icode = fields[idx["pdbx_PDB_ins_code"]] if "pdbx_PDB_ins_code" in idx else "?"
        altloc = fields[idx["label_alt_id"]] if "label_alt_id" in idx else "?"
        element = fields[idx["type_symbol"]].upper() if "type_symbol" in idx else ""
        atoms.append(
            Atom(
                group=fields[idx["group_PDB"]].upper(),
                name=fields[idx[name_key]].strip('"'),
                altloc="" if altloc in (".", "?") else altloc,
                resname=fields[idx[comp_key]].upper(),
                chain=fields[idx[chain_key]],
                resseq=resseq,
                icode="" if icode in (".", "?") else icode,
                element="" if element in (".", "?") else element,
                x=float(fields[idx["Cartn_x"]]),
                y=float(fields[idx["Cartn_y"]]),
                z=float(fields[idx["Cartn_z"]]),
            )
        )
    return atoms


def read_structure(path: str | Path, *, keep_altloc: str = "first") -> Structure:
    """Read a .pdb/.ent/.cif/.mmcif file (optionally .gz) into a Structure.

    Parameters
    ----------
    path:
        Coordinate file to read.
    keep_altloc:
        ``"first"`` keeps the first alternate conformer seen for each atom,
        which is the convention used throughout this toolkit so that atom
        counts are reproducible.  ``"all"`` keeps every record.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Structure file not found: {path}")

    suffixes = [s.lower() for s in path.suffixes]
    is_cif = any(s in (".cif", ".mmcif") for s in suffixes)
    is_pdbqt = any(s == ".pdbqt" for s in suffixes)

    with _open_text(path) as handle:
        atoms = _parse_cif(handle) if is_cif else _parse_pdb(handle, pdbqt=is_pdbqt)

    if not atoms:
        raise ValueError(f"No atom records parsed from {path}")

    if keep_altloc == "first":
        seen: set[tuple] = set()
        filtered = []
        for atom in atoms:
            if atom.altloc:
                key = (atom.chain, atom.resseq, atom.icode, atom.name)
                if key in seen:
                    continue
                seen.add(key)
            filtered.append(atom)
        atoms = filtered

    return Structure(atoms, source=path)


def read_poses(path: str | Path) -> list[tuple[float | None, Structure]]:
    """Read every MODEL of a Vina output PDBQT as (affinity, Structure).

    Vina writes the binding affinity of each pose in a REMARK line:
    ``REMARK VINA RESULT:   -9.5   0.000   0.000``.  The affinity is returned
    alongside the coordinates so that a pose and its score can never be paired
    up incorrectly downstream.
    """
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Pose file not found: {path}")

    poses: list[tuple[float | None, Structure]] = []
    current: list[str] = []
    affinity: float | None = None

    def flush() -> None:
        nonlocal current, affinity
        if current:
            atoms = _parse_pdb(iter(current), pdbqt=True)
            if atoms:
                poses.append((affinity, Structure(atoms, source=path)))
        current, affinity = [], None

    with _open_text(path) as handle:
        for line in handle:
            if line.startswith("MODEL"):
                flush()
                continue
            if line.startswith("ENDMDL"):
                flush()
                continue
            if line.startswith("REMARK") and "VINA RESULT" in line:
                parts = line.split(":", 1)[-1].split()
                if parts:
                    try:
                        affinity = float(parts[0])
                    except ValueError:
                        affinity = None
                continue
            current.append(line)
    flush()

    if not poses:
        raise ValueError(f"No poses parsed from {path}")
    return poses
