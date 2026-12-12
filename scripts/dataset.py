"""Shared paths and transition-metal elements for dataset audits."""

from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from rdkit import Chem

ROOT = Path(__file__).resolve().parents[1]
TM = set(range(21, 31)) | set(range(39, 49)) | set(range(72, 81)) | {57, 71}


def explicit_h_parser(*, sanitize: bool) -> "Chem.SmilesParserParams":
    from rdkit import Chem

    params = Chem.SmilesParserParams()
    # The RDKit binary accepts bools. Its bundled property setters omit their types.
    params.removeHs = False  # type: ignore[assignment]
    params.sanitize = sanitize  # type: ignore[assignment]
    return params


CSD_SHA256 = "f9b5916ff14520a05e4c549f2140d6ae42cd92d6fc712037cf100c8eccdef991"
