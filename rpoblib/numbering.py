"""Resolve *M. tuberculosis* rpoB literature numbering against a structure.

Why this module exists
----------------------
Three numbering systems collide in this project:

``literature``
    The convention used in the TB drug-resistance field and in this study:
    S450, H445, D435, RRDR 426-452, and the two mutations of interest,
    V170 and I491.

``reference`` (UniProt P9WGY9 / Rv0667)
    The canonical rpoB entry.  Its translation starts six residues upstream of
    the ORF the literature numbers from, so ``reference = literature + 6``.

``structure`` (author numbering in a PDB/mmCIF entry)
    Whatever the depositors chose.  For 5UHB this happens to equal the UniProt
    numbering, but that must be *measured*, never assumed.

Taking literature numbers into a structure without translating them is the
error this module is built to prevent.  In 5UHB, author ``C:170`` and ``C:491``
are both GLY; the residues the study is about are at ``C:176`` (VAL) and
``C:497`` (ILE).  Reading the untranslated positions, or reading chain D
(which is rpoC, not rpoB), produces mutation-to-ligand distances of tens of
angstroms and the false conclusion that both sites are distal from rifampicin.

The mapping is derived by anchoring contiguous runs of observed residues onto
the reference sequence and is then *verified* residue by residue.  Nothing is
returned unless every mapped position has matching residue identity.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

from .structure import THREE_TO_ONE, Structure

__all__ = [
    "LITERATURE_TO_REFERENCE_OFFSET",
    "ChainMapping",
    "ResidueMapper",
    "MappingError",
    "read_fasta",
]

# reference (UniProt P9WGY9) position = literature position + 6
LITERATURE_TO_REFERENCE_OFFSET = 6

# Literature-numbered landmarks used to self-check the reference sequence.
# Drawn from the rifampicin-resistance literature: these are the positions whose
# identities are quoted in essentially every rpoB resistance paper.
LITERATURE_ANCHORS: dict[int, str] = {
    430: "L", 431: "S", 432: "Q", 434: "M", 435: "D",
    441: "S", 445: "H", 450: "S", 452: "L",
    170: "V", 491: "I",
}

MIN_ANCHOR_RUN = 12  # shortest contiguous run accepted as a unique anchor


class MappingError(RuntimeError):
    """Raised when a structure cannot be mapped onto the reference safely."""


@dataclass(frozen=True, slots=True)
class MappedResidue:
    literature: int
    reference: int
    structure: int
    one_letter: str
    three_letter: str

    def describe(self, chain: str) -> str:
        return (
            f"{self.one_letter}{self.literature} (literature) -> "
            f"reference {self.reference} -> {chain}:{self.structure} "
            f"[{self.three_letter}]"
        )


@dataclass
class ChainMapping:
    """A verified bidirectional map between reference and structure numbering."""

    chain: str
    reference_to_structure: dict[int, int] = field(repr=False)
    structure_to_reference: dict[int, int] = field(repr=False)
    segments: list[tuple[int, int, int]] = field(default_factory=list)
    n_observed: int = 0
    n_mapped: int = 0

    @property
    def offsets(self) -> sorted:  # type: ignore[valid-type]
        return sorted({seg[2] for seg in self.segments})

    @property
    def is_uniform(self) -> bool:
        """True when a single constant offset explains the whole chain."""
        return len(self.offsets) == 1

    @property
    def uniform_offset(self) -> int | None:
        return self.offsets[0] if self.is_uniform else None

    def summary(self) -> str:
        lines = [
            f"chain {self.chain}: {self.n_mapped}/{self.n_observed} observed "
            f"residues mapped to the reference",
        ]
        if self.is_uniform:
            lines.append(
                f"  structure author numbering = reference numbering "
                f"{self.uniform_offset:+d}"
            )
        else:
            lines.append(f"  {len(self.segments)} segments with offsets {self.offsets}")
            for ref_start, length, offset in self.segments:
                lines.append(
                    f"    reference {ref_start}-{ref_start + length - 1} "
                    f"-> structure {ref_start + offset}-{ref_start + length - 1 + offset} "
                    f"(offset {offset:+d})"
                )
        return "\n".join(lines)


class ResidueMapper:
    """Translate literature rpoB positions into structure author numbering."""

    def __init__(
        self,
        structure: Structure,
        reference_sequence: str,
        *,
        chain: str | None = None,
        literature_offset: int = LITERATURE_TO_REFERENCE_OFFSET,
    ) -> None:
        self.structure = structure
        self.reference = _clean_sequence(reference_sequence)
        self.literature_offset = literature_offset
        self._validate_reference()
        self.chain = chain if chain is not None else self.detect_chain()
        self.mapping = self._build_mapping(self.chain)

    # -- reference ------------------------------------------------------- #

    def _validate_reference(self) -> None:
        """Fail fast if the supplied reference is not Mtb rpoB."""
        if len(self.reference) < 1000:
            raise MappingError(
                f"Reference sequence is only {len(self.reference)} residues; "
                "rpoB is ~1170. Check that the correct FASTA was supplied."
            )
        mismatches = []
        for lit_pos, expected in sorted(LITERATURE_ANCHORS.items()):
            ref_pos = lit_pos + self.literature_offset
            if not 1 <= ref_pos <= len(self.reference):
                mismatches.append(f"{expected}{lit_pos}: outside reference")
                continue
            found = self.reference[ref_pos - 1]
            if found != expected:
                mismatches.append(
                    f"{expected}{lit_pos}: reference position {ref_pos} is {found}"
                )
        if mismatches:
            raise MappingError(
                "Reference sequence does not match known rpoB landmarks under "
                f"literature offset +{self.literature_offset}:\n  "
                + "\n  ".join(mismatches)
                + "\nThe reference is not Mtb rpoB, or the offset is wrong."
            )

    # -- chain detection ------------------------------------------------- #

    def detect_chain(self) -> str:
        """Pick the chain whose sequence best matches the rpoB reference.

        Chain size is deliberately *not* used.  In 5UHB the largest chain is
        rpoC (1268 residues) rather than rpoB (1127), so a size heuristic picks
        the wrong subunit -- exactly the mistake the legacy scripts made.
        """
        best_chain, best_score = None, 0.0
        scores: dict[str, float] = {}
        for chain in self.structure.chains():
            try:
                positions, seq = self.structure.polymer_sequence(chain)
            except ValueError:
                continue
            if len(seq) < 100:
                continue
            score = _coverage_score(seq, self.reference)
            scores[chain] = score
            if score > best_score:
                best_chain, best_score = chain, score
        if best_chain is None or best_score < 0.5:
            detail = ", ".join(f"{c}={s:.2f}" for c, s in sorted(scores.items()))
            raise MappingError(
                "No chain matches the rpoB reference sequence "
                f"(best coverage {best_score:.2f}). Per-chain coverage: {detail}"
            )
        self.chain_scores = scores
        return best_chain

    # -- mapping --------------------------------------------------------- #

    def _build_mapping(self, chain: str) -> ChainMapping:
        positions, seq = self.structure.polymer_sequence(chain)
        if not positions:
            raise MappingError(f"Chain {chain} contains no amino-acid residues")

        ref_to_struct: dict[int, int] = {}
        struct_to_ref: dict[int, int] = {}
        segments: list[tuple[int, int, int]] = []

        for run_positions, run_seq in _contiguous_runs(positions, seq):
            if len(run_seq) < MIN_ANCHOR_RUN:
                continue  # too short to place unambiguously; skipped, not guessed
            ref_start = _unique_index(self.reference, run_seq)
            if ref_start is None:
                continue
            offset = run_positions[0] - (ref_start + 1)
            segments.append((ref_start + 1, len(run_seq), offset))
            for i, struct_pos in enumerate(run_positions):
                ref_pos = ref_start + 1 + i
                ref_to_struct[ref_pos] = struct_pos
                struct_to_ref[struct_pos] = ref_pos

        if not ref_to_struct:
            raise MappingError(
                f"Could not anchor any residue run of chain {chain} onto the "
                "reference. The chain may be a different protein, or the "
                "structure may be heavily mutated relative to the reference."
            )

        mapping = ChainMapping(
            chain=chain,
            reference_to_structure=ref_to_struct,
            structure_to_reference=struct_to_ref,
            segments=sorted(segments),
            n_observed=len(positions),
            n_mapped=len(ref_to_struct),
        )
        self._verify(mapping)
        return mapping

    def _verify(self, mapping: ChainMapping) -> None:
        """Confirm every mapped pair has identical residue identity."""
        bad: list[str] = []
        for ref_pos, struct_pos in mapping.reference_to_structure.items():
            expected = self.reference[ref_pos - 1]
            resname = self.structure.residue_name(mapping.chain, struct_pos)
            found = THREE_TO_ONE.get(resname or "", "?")
            if found != expected:
                bad.append(
                    f"reference {ref_pos} ({expected}) -> "
                    f"{mapping.chain}:{struct_pos} ({resname}/{found})"
                )
                if len(bad) >= 10:
                    break
        if bad:
            raise MappingError(
                "Residue identity check failed for the derived mapping:\n  "
                + "\n  ".join(bad)
            )

        coverage = mapping.n_mapped / max(mapping.n_observed, 1)
        if coverage < 0.90:
            raise MappingError(
                f"Only {coverage:.1%} of observed residues in chain "
                f"{mapping.chain} could be anchored to the reference; refusing "
                "to emit a partial mapping."
            )

    # -- public translation ---------------------------------------------- #

    def literature_to_structure(self, literature_position: int) -> int:
        """Return the structure author numbering for a literature position."""
        ref = literature_position + self.literature_offset
        try:
            return self.mapping.reference_to_structure[ref]
        except KeyError:
            raise MappingError(
                f"Literature position {literature_position} (reference {ref}) is "
                f"not observed in chain {self.chain}. It is either disordered in "
                "this structure or outside the modelled region."
            ) from None

    def structure_to_literature(self, structure_position: int) -> int:
        try:
            return (
                self.mapping.structure_to_reference[structure_position]
                - self.literature_offset
            )
        except KeyError:
            raise MappingError(
                f"Structure position {self.chain}:{structure_position} is not "
                "mapped to the reference."
            ) from None

    def resolve(self, literature_position: int, expected: str | None = None) -> MappedResidue:
        """Translate a position and assert the residue identity found there."""
        struct_pos = self.literature_to_structure(literature_position)
        resname = self.structure.residue_name(self.chain, struct_pos)
        one = THREE_TO_ONE.get(resname or "", "?")
        if expected is not None and one != expected.upper():
            raise MappingError(
                f"Expected {expected} at literature position {literature_position} "
                f"but {self.chain}:{struct_pos} is {resname} ({one}). "
                "Do not proceed: the mutation-to-structure mapping is wrong."
            )
        return MappedResidue(
            literature=literature_position,
            reference=literature_position + self.literature_offset,
            structure=struct_pos,
            one_letter=one,
            three_letter=resname or "UNK",
        )

    def resolve_range(self, start: int, end: int) -> tuple[int, int]:
        """Translate an inclusive literature range (e.g. the RRDR)."""
        if start > end:
            raise ValueError("start must not exceed end")
        return self.literature_to_structure(start), self.literature_to_structure(end)

    def report(self) -> str:
        lines = [self.mapping.summary()]
        lines.append(
            f"  literature numbering = reference numbering "
            f"-{self.literature_offset}"
        )
        if self.mapping.is_uniform:
            total = self.mapping.uniform_offset + self.literature_offset
            lines.append(
                f"  => structure author numbering = literature numbering {total:+d}"
            )
        return "\n".join(lines)


# --------------------------------------------------------------------------- #
# Helpers
# --------------------------------------------------------------------------- #

def _clean_sequence(sequence: str) -> str:
    return "".join(ch for ch in sequence.upper() if ch.isalpha())


def _contiguous_runs(
    positions: Sequence[int], sequence: str
) -> list[tuple[list[int], str]]:
    """Split a chain into runs of consecutive author numbering."""
    runs: list[tuple[list[int], str]] = []
    current_pos: list[int] = []
    current_seq: list[str] = []
    for i, pos in enumerate(positions):
        if current_pos and pos != current_pos[-1] + 1:
            runs.append((current_pos, "".join(current_seq)))
            current_pos, current_seq = [], []
        current_pos.append(pos)
        current_seq.append(sequence[i])
    if current_pos:
        runs.append((current_pos, "".join(current_seq)))
    return runs


def _unique_index(haystack: str, needle: str) -> int | None:
    """Return the index of `needle` in `haystack` only if it occurs once."""
    first = haystack.find(needle)
    if first == -1:
        return None
    if haystack.find(needle, first + 1) != -1:
        return None
    return first


def _coverage_score(chain_seq: str, reference: str, window: int = 30) -> float:
    """Fraction of sampled windows of a chain found verbatim in the reference."""
    if len(chain_seq) < window:
        return 0.0
    step = max(1, (len(chain_seq) - window) // 40)
    hits = total = 0
    for start in range(0, len(chain_seq) - window + 1, step):
        total += 1
        if reference.find(chain_seq[start:start + window]) != -1:
            hits += 1
    return hits / max(total, 1)


def read_fasta(path: str | Path) -> str:
    """Read the first record of a FASTA file as a bare sequence string."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"FASTA file not found: {path}")
    lines: list[str] = []
    started = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if started:
                break
            started = True
            continue
        lines.append(line.strip())
    sequence = _clean_sequence("".join(lines))
    if not sequence:
        raise ValueError(f"No sequence found in {path}")
    return sequence
