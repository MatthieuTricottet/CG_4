"""Value store of a CG4 producer: a ``cg3.latex_values.ValueStore`` writing into CG_4."""

from __future__ import annotations

import os
from pathlib import Path

from cg3.latex_values import ValueStore

from cg4 import paths


def _relative(source: str | os.PathLike[str]) -> str:
    """*source* relative to the CG4 root when possible (stable across machines)."""
    path = Path(source).resolve()
    try:
        return path.relative_to(paths.PROJECT_ROOT).as_posix()
    except ValueError:
        return path.as_posix()


def value_store(producer: str, source: str | os.PathLike[str] | None = None) -> ValueStore:
    """Return the store of *producer*; ``write()`` creates ``CG_4/paper/values/<producer>.tex``."""
    store = ValueStore(producer, directory=paths.VALUES_DIR)
    if source is not None:
        store.source = _relative(source)
    return store
