"""Paths of the CG4 project (Paper IV) and of the CG3 checkout it reads.

Everything Paper IV writes goes under ``PROJECT_ROOT`` (CG_4). Input data and
the Paper III samples are read from the CG3 checkout through ``cg3.paths``
(``cg3.paths.PROJECT_ROOT``, overridable with the ``CG3_ROOT`` environment
variable). Nothing here writes into CG_3.
"""

from __future__ import annotations

import os
from pathlib import Path

from cg3 import paths as cg3_paths

ROOT_ENV_VAR = "CG4_ROOT"


def _is_cg4_root(path: Path) -> bool:
    return (path / "pyproject.toml").is_file() and (path / "src" / "cg4").is_dir()


def resolve_project_root(environ: os._Environ[str] | dict[str, str] = os.environ) -> Path:
    """Return the CG4 root: ``CG4_ROOT`` if set, else the checkout holding this file."""
    override = environ.get(ROOT_ENV_VAR)
    root = Path(override).expanduser().resolve() if override else Path(__file__).resolve().parents[2]
    if not _is_cg4_root(root):
        raise RuntimeError(f"{root} is not a CG4 checkout (no pyproject.toml and src/cg4). "
                           f"Install cg4 in editable mode (`pip install -e .`) or set {ROOT_ENV_VAR}.")
    return root


PROJECT_ROOT = resolve_project_root()
CG3_ROOT = cg3_paths.PROJECT_ROOT

SOURCE_DIR = PROJECT_ROOT / "src"
ANALYSES_DIR = PROJECT_ROOT / "analyses"      # registered SDSS calibrations and, later, DESI/GAMA analyses
DESIGN_DIR = PROJECT_ROOT / "design"          # design and power calculations of the pre-registration
DOCS_DIR = PROJECT_ROOT / "docs"
PAPER_DIR = PROJECT_ROOT / "paper"
VALUES_DIR = PAPER_DIR / "values"             # generated \defval fragments (versioned)
VALUES_INDEX = VALUES_DIR / "index.tex"
OUTPUT_DIR = PROJECT_ROOT / "output"          # not versioned
LOG_DIR = OUTPUT_DIR / "logs"

# Paper III code that the Paper IV calibrations reuse (read only).
CG3_ANALYSES_DIR = cg3_paths.ANALYSES_DIR
