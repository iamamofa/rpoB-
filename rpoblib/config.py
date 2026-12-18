"""Load config/study.yaml.

PyYAML is in the conda environment but is not guaranteed on a bare machine, so
a small parser covers the subset of YAML this project's config uses (nested
maps, lists of scalars, lists of maps, comments, quoted strings).  PyYAML is
preferred whenever it is importable.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

__all__ = ["StudyConfig", "load_config", "find_config", "PROJECT_ROOT"]

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_CONFIG = PROJECT_ROOT / "config" / "study.yaml"


def _coerce(token: str) -> Any:
    text = token.strip()
    if not text:
        return ""
    if text[0] in "\"'" and text[-1] == text[0] and len(text) >= 2:
        return text[1:-1]
    low = text.lower()
    if low in ("true", "yes", "on"):
        return True
    if low in ("false", "no", "off"):
        return False
    if low in ("null", "none", "~"):
        return None
    try:
        return int(text)
    except ValueError:
        pass
    try:
        return float(text)
    except ValueError:
        pass
    if text.startswith("[") and text.endswith("]"):
        inner = text[1:-1].strip()
        return [_coerce(p) for p in inner.split(",")] if inner else []
    return text


def _strip_comment(line: str) -> str:
    out, quote = [], None
    for ch in line:
        if quote:
            out.append(ch)
            if ch == quote:
                quote = None
        elif ch in "\"'":
            quote = ch
            out.append(ch)
        elif ch == "#":
            break
        else:
            out.append(ch)
    return "".join(out).rstrip()


def _mini_yaml(text: str) -> dict:
    """Parse the subset of YAML used by config/study.yaml.

    Supports nested maps, block lists of scalars, block lists of maps, inline
    flow lists, comments and quoted strings.  Anything else raises rather than
    being silently misread.
    """
    lines: list[tuple[int, str]] = []
    for raw in text.splitlines():
        stripped = _strip_comment(raw)
        if stripped.strip():
            lines.append((len(stripped) - len(stripped.lstrip(" ")), stripped.strip()))

    def parse_block(index: int, indent: int) -> tuple[Any, int]:
        if index >= len(lines):
            return {}, index
        if lines[index][1].startswith("- "):
            return parse_list(index, indent)
        return parse_map(index, indent)

    def parse_map(index: int, indent: int) -> tuple[dict, int]:
        node: dict = {}
        while index < len(lines):
            level, body = lines[index]
            if level < indent:
                break
            if level > indent:
                raise ValueError(f"Unexpected indentation at: {body!r}")
            if body.startswith("- "):
                break
            if ":" not in body:
                raise ValueError(f"Cannot parse config line: {body!r}")
            key, _, value = body.partition(":")
            key, value = key.strip(), value.strip()
            index += 1
            if value:
                node[key] = _coerce(value)
            elif index < len(lines) and lines[index][0] > indent:
                node[key], index = parse_block(index, lines[index][0])
            elif (
                index < len(lines)
                and lines[index][0] == indent
                and lines[index][1].startswith("- ")
            ):
                # A list may sit at the same indentation as its parent key.
                node[key], index = parse_list(index, indent)
            else:
                node[key] = {}
        return node, index

    def parse_list(index: int, indent: int) -> tuple[list, int]:
        node: list = []
        while index < len(lines):
            level, body = lines[index]
            if level != indent or not body.startswith("- "):
                break
            item = body[2:].strip()
            index += 1
            if ":" in item and item[0] not in "\"'[":
                key, _, value = item.partition(":")
                entry: dict = {value and key.strip() or key.strip(): _coerce(value)} if value else {}
                if not value:
                    entry = {}
                    child_indent = indent + 2
                    if index < len(lines) and lines[index][0] > indent:
                        child_indent = lines[index][0]
                    entry[key.strip()], index = parse_block(index, child_indent)
                # Absorb sibling keys belonging to this list item.
                while index < len(lines) and lines[index][0] == indent + 2:
                    sub, index = parse_map(index, indent + 2)
                    entry.update(sub)
                node.append(entry)
            else:
                node.append(_coerce(item))
        return node, index

    root, consumed = parse_block(0, lines[0][0] if lines else 0)
    if consumed < len(lines):
        raise ValueError(f"Unparsed config content starting at: {lines[consumed][1]!r}")
    return root if isinstance(root, dict) else {}


def _parse(text: str) -> dict:
    try:
        import yaml  # type: ignore
    except ImportError:
        return _mini_yaml(text)
    return yaml.safe_load(text) or {}


@dataclass(frozen=True, slots=True)
class Mutation:
    label: str
    position: int
    wild_type: str
    mutant: str


class StudyConfig:
    """Typed accessors over the parsed configuration."""

    def __init__(self, data: dict, path: Path, root: Path) -> None:
        self.data = data
        self.path = path
        self.root = root

    # -- path handling --------------------------------------------------- #

    def resolve(self, value: str | Path) -> Path:
        candidate = Path(value)
        return candidate if candidate.is_absolute() else (self.root / candidate)

    def get(self, *keys: str, default: Any = None) -> Any:
        node: Any = self.data
        for key in keys:
            if not isinstance(node, dict) or key not in node:
                return default
            node = node[key]
        return node

    def require(self, *keys: str) -> Any:
        sentinel = object()
        value = self.get(*keys, default=sentinel)
        if value is sentinel:
            raise KeyError(f"Missing required config key: {'.'.join(keys)} in {self.path}")
        return value

    # -- convenience ----------------------------------------------------- #

    @property
    def literature_offset(self) -> int:
        return int(self.get("reference", "literature_offset", default=6))

    @property
    def reference_fasta(self) -> Path:
        return self.resolve(self.require("reference", "fasta"))

    @property
    def structure_path(self) -> Path:
        return self.resolve(self.require("structure", "path"))

    @property
    def pdb_id(self) -> str:
        return str(self.get("structure", "pdb_id", default="5UHB"))

    @property
    def chain(self) -> str | None:
        value = self.get("structure", "chain", default="auto")
        return None if str(value).lower() in ("auto", "none", "") else str(value)

    @property
    def ligand_resname(self) -> str:
        return str(self.get("structure", "ligand_resname", default="RFP"))

    @property
    def mutations(self) -> list[Mutation]:
        out = []
        for entry in self.get("mutations", default=[]) or []:
            out.append(
                Mutation(
                    label=str(entry["label"]),
                    position=int(entry["position"]),
                    wild_type=str(entry["wild_type"]).upper(),
                    mutant=str(entry["mutant"]).upper(),
                )
            )
        return out

    @property
    def rrdr(self) -> tuple[int, int]:
        return (
            int(self.get("regions", "rrdr", "start", default=426)),
            int(self.get("regions", "rrdr", "end", default=452)),
        )

    @property
    def group_order(self) -> list[str]:
        value = self.get("phenotype", "group_order", default=["WT", "I491F", "V170F"])
        return [str(v) for v in value]

    @property
    def critical_concentration(self) -> float:
        return float(self.get("phenotype", "critical_concentration_ug_ml", default=1.0))


def find_config(explicit: str | Path | None = None) -> Path:
    if explicit is not None:
        path = Path(explicit)
        if not path.is_file():
            raise FileNotFoundError(f"Config file not found: {path}")
        return path
    if DEFAULT_CONFIG.is_file():
        return DEFAULT_CONFIG
    raise FileNotFoundError(f"No config found at {DEFAULT_CONFIG}")


def load_config(path: str | Path | None = None) -> StudyConfig:
    resolved = find_config(path)
    data = _parse(resolved.read_text(encoding="utf-8"))
    return StudyConfig(data, resolved, resolved.resolve().parents[1])
