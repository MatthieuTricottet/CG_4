"""Tests of the CG4 layer: paths, value store, producer registry and value index."""

from cg3 import paths as cg3_paths
from cg3.latex_values import find_duplicate_keys, read_fragments, render_index

from cg4 import paths
from cg4.producers import PRODUCERS, by_name
from cg4.values import value_store


def test_roots_are_distinct_checkouts():
    assert paths.PROJECT_ROOT != paths.CG3_ROOT
    assert (paths.CG3_ROOT / "src" / "cg3").is_dir()
    assert paths.VALUES_DIR.is_relative_to(paths.PROJECT_ROOT)
    assert not paths.VALUES_DIR.is_relative_to(cg3_paths.PROJECT_ROOT)


def test_value_store_writes_into_cg4(tmp_path):
    store = value_store("claude_dummy", source=paths.DESIGN_DIR / "dummy.py")
    assert store.path == paths.VALUES_DIR / "claude_dummy.tex"
    assert store.source == "design/dummy.py"


def test_producers_are_unique_and_exist():
    names = [p.name for p in PRODUCERS]
    assert len(names) == len(set(names))
    for p in PRODUCERS:
        assert p.script.is_file(), p.script
        assert p.script.is_relative_to(paths.PROJECT_ROOT)
        assert p.output == p.script.with_suffix(".txt")
    assert [p.name for p in by_name(names[::-1])] == names


def test_fragments_match_producers_and_index():
    fragments = read_fragments(paths.VALUES_DIR)
    assert set(fragments) <= {p.name for p in PRODUCERS}
    assert not find_duplicate_keys(fragments)
    expected = render_index([p.name for p in PRODUCERS if p.values_path.exists()], paths.VALUES_DIR.name)
    assert paths.VALUES_INDEX.read_text(encoding="utf-8") == expected


def test_no_key_shared_with_paper_iii():
    """Paper IV keys must not collide with the Paper III fragments (one could input both)."""
    cg4_keys = {k for keys in read_fragments(paths.VALUES_DIR).values() for k in keys}
    cg3_keys = {k for keys in read_fragments(cg3_paths.VALUES_DIR).values() for k in keys}
    assert not cg4_keys & cg3_keys
