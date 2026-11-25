"""Shared fixtures for the Python test suite."""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Tuple

import pytest

DATASET = Path(__file__).resolve().parent.parent / "dataset_biopython"

GENBANK_SUFFIXES = (".gb", ".gbk", ".gbwithparts", ".seq")

# Deliberately malformed files of the Biopython test suite, with a fragment
# of the error reason gbff_toolbox reports for each.
INVALID_FILES: Dict[str, str] = {
    "invalid_misc_feature.gb": "without a location",
    "invalid_product.gb": "unexpected text after a qualifier",
    "negative_location.gb": "negative positions",
}


def genbank_files() -> List[Path]:
    return sorted(p for p in DATASET.iterdir() if p.name.endswith(GENBANK_SUFFIXES))


def valid_files() -> List[Path]:
    return [p for p in genbank_files() if p.name not in INVALID_FILES]


def read_fasta(path: Path) -> List[Tuple[str, str]]:
    entries: List[Tuple[str, str]] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            entries.append((line[1:], ""))
        elif entries:
            header, seq = entries[-1]
            entries[-1] = (header, seq + line.strip())
    return entries


@pytest.fixture(scope="session")
def dataset() -> Path:
    return DATASET


@pytest.fixture(scope="session")
def nc_005816(dataset):
    from gbff_toolbox import GBFFParser

    return GBFFParser.parse_record_file(dataset / "NC_005816.gb", seq_parse=True, write=False)


@pytest.fixture(scope="session")
def nc_000932(dataset):
    from gbff_toolbox import GBFFParser

    return GBFFParser.parse_record_file(dataset / "NC_000932.gb", seq_parse=True, write=False)
