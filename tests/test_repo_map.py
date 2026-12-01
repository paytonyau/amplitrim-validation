"""validation/repo_map.py: every file of validation/, tests/ and site-build/ is placed in a group, and docs/REPO_MAP.md is what the generator writes."""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "validation"))
import repo_map as M  # noqa: E402


def test_no_file_is_left_without_a_group():
    bad = M.classify()["unplaced"]
    assert not bad["validation"] and not bad["tests"], bad          # a new file must be added to SCRIPT_GROUPS or TEST_GROUPS in validation/repo_map.py


def test_the_map_is_what_the_generator_writes_and_lists_every_file():
    doc = (ROOT / "docs" / "REPO_MAP.md").read_text(encoding="utf-8").replace("\r\n", "\n")
    assert doc == M.markdown(), "run: python validation/repo_map.py"
    for folder in ("validation", "tests", "site-build"):
        for f in M.names_in(folder):
            assert f"`{f}`" in doc, (folder, f)


def test_every_test_of_a_script_sits_with_that_script():
    c = M.classify()
    for f, (group, script) in c["tests"].items():
        if script and script in c["validation"]:
            assert group == c["validation"][script], (f, group, script)


def test_the_two_new_scripts_are_placed():
    c = M.classify()["validation"]
    assert c["layout.py"] == c["repo_map.py"] == "Data drive and results: organise, inspect, collect"
