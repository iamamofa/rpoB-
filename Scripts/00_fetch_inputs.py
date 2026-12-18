#!/usr/bin/env python3
"""Download the reference structure and sequence this study depends on.

Fetches PDB 5UHB (M. tuberculosis RNAP holoenzyme with rifampicin) and the
UniProt rpoB entry, verifying each file before it is written so that a
truncated or error-page download never reaches the analysis.

    python Scripts/00_fetch_inputs.py
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import shutil
import sys
import tempfile
from urllib.error import HTTPError, URLError
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from rpoblib.config import load_config  # noqa: E402

RCSB_CIF = "https://files.rcsb.org/download/{pdb_id}.cif.gz"
RCSB_PDB = "https://files.rcsb.org/download/{pdb_id}.pdb.gz"
UNIPROT_FASTA = "https://rest.uniprot.org/uniprotkb/{accession}.fasta"

# A generic client name: this request must not carry user or project details.
USER_AGENT = "rpoB-analysis-toolkit/2.0 (structural bioinformatics pipeline)"


def download(url: str, *, timeout: int = 120) -> bytes:
    request = Request(url, headers={"User-Agent": USER_AGENT})
    with urlopen(request, timeout=timeout) as response:
        return response.read()


def fetch_structure(pdb_id: str, destination: Path, *, overwrite: bool) -> Path:
    if destination.is_file() and not overwrite:
        print(f"  structure already present: {destination}")
        return destination

    url = (RCSB_CIF if destination.suffix.lower() in (".cif", ".mmcif") else RCSB_PDB)
    url = url.format(pdb_id=pdb_id.upper())
    print(f"  downloading {url}")
    payload = gzip.decompress(download(url))

    text = payload.decode("utf-8", errors="replace")
    if "_atom_site." not in text and "\nATOM  " not in text:
        raise ValueError(f"{pdb_id} download contains no coordinate records")

    destination.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        "wb", delete=False, dir=destination.parent
    ) as handle:
        handle.write(payload)
        temporary = Path(handle.name)
    shutil.move(str(temporary), destination)
    print(f"  wrote {destination} ({len(payload) / 1e6:.1f} MB)")
    return destination


def fetch_sequence(accession: str, destination: Path, *, overwrite: bool) -> Path:
    if destination.is_file() and not overwrite:
        print(f"  reference sequence already present: {destination}")
        return destination

    url = UNIPROT_FASTA.format(accession=accession)
    print(f"  downloading {url}")
    text = download(url).decode("utf-8")
    if not text.startswith(">"):
        raise ValueError(f"UniProt response for {accession} is not FASTA")

    sequence = "".join(line.strip() for line in text.splitlines()[1:])
    if len(sequence) < 1000:
        raise ValueError(
            f"{accession} returned only {len(sequence)} residues; rpoB is ~1178. "
            "The accession is wrong or the download was truncated."
        )

    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(text, encoding="utf-8")
    print(f"  wrote {destination} ({len(sequence)} residues)")
    return destination


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--config", type=Path, default=None)
    parser.add_argument("--overwrite", action="store_true",
                        help="Re-download files that already exist")
    args = parser.parse_args()

    try:
        config = load_config(args.config)
        print(f"Fetching study inputs into {config.root}")
        fetch_structure(config.pdb_id, config.structure_path, overwrite=args.overwrite)
        fetch_sequence(
            str(config.require("reference", "uniprot_accession")),
            config.reference_fasta,
            overwrite=args.overwrite,
        )
    except (OSError, ValueError, KeyError, HTTPError, URLError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        return 2

    print("\nNext: python Scripts/Structural/map_residues.py")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
