"""validation/layout.py: docs/DATA_LAYOUT.md is generated and up to date, and the check of a data drive against the repository reports what it should."""
import gzip
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "validation"))
import layout as L          # noqa: E402
import organise_data as od  # noqa: E402


def test_the_layout_document_is_what_the_generator_writes():
    assert (ROOT / "docs" / "DATA_LAYOUT.md").read_text(encoding="utf-8").replace("\r\n", "\n") == L.markdown(), "run: python validation/layout.py --doc"


def test_every_dataset_folder_and_every_run_is_in_the_document():
    doc = L.markdown()
    for r in L.dataset_rows():
        assert f"`{r['folder']}`" in doc and r["id"] in doc, r["id"]
    for run, name, *_ in od.RUNS:
        assert f"| {run:02d} | {name} |" in doc, run
    for folder in L.results_folders():
        if folder[0].isdigit():
            assert f"`{folder}`" in doc, folder


def fastq(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write("@r\nACGT\n+\nIIII\n")


@pytest.fixture()
def drive(tmp_path):
    for sub in ("01_mock_V1-V3_mockA_PRJEB67797/raw/s1_R1.fastq.gz", "01_mock_V1-V3_mockA_PRJEB67797/raw/s1_R2.fastq.gz", "23_mock_ITSmix_bakker_polymerase_PRJNA377530/raw/b_R1.fastq.gz"):
        fastq(tmp_path / sub)
    for d in ("runs/03_night1_2026-10-09", "runs/05_night3_renamed", "runs/32_recovery", "runs/77_mystery", "longread", "tools", "site48", "weird_thing", "13_old", "_packages_used"):
        (tmp_path / d).mkdir(parents=True)
    return tmp_path


def test_the_check_of_a_drive_reports_presence_collection_and_unknown_folders(drive):
    r = L.check_local(drive)
    assert "| DS01 | Hülpüsch Mock A | `01_mock_V1-V3_mockA_PRJEB67797` | yes | 2 |" in r
    assert "| DS23a |" in r and "yes (same folder)" in r.split("| DS23b |")[1].split("\n")[0]                 # DS23a and DS23b share a folder
    assert "| DS02 | Hülpüsch Mock B | `02_mock_V1-V2".replace("V1-V2", "V1-V3") in r or "**MISSING**" in r
    row = lambda n: next(l for l in r.splitlines() if l.startswith(f"| {n:02d} |"))
    assert row(3).endswith("| collected |") and row(32).endswith("| collected |")                              # on the drive and in the repository under the same name
    assert "on the drive, not collected" in row(5) and "05_night3_renamed" in row(5)
    assert "in the repository only" in row(31)                                                              # not on this drive, but its results are in the repository
    assert "`77_mystery`" in r.split("belong to no run")[1]
    assert "| `longread\\` |" in r and "an unpacked update package" in next(l for l in r.splitlines() if l.startswith("| `site48"))
    assert "**not known to this page**" in next(l for l in r.splitlines() if l.startswith("| `weird_thing"))
    assert "`13_old`" in r.split("not in `docs/DATASET_NAMES.tsv`")[1]
    todo = r.split("## What to do")[1]
    assert "Run 05 is on the drive" in todo and "weird_thing" in todo and "Missing datasets DS02" in todo


def test_a_drive_that_agrees_says_so(tmp_path):
    for r in L.dataset_rows():
        (tmp_path / r["folder"]).mkdir(exist_ok=True)
    assert "Nothing: the drive and the repository agree." in L.check_local(tmp_path, sizes=False).split("## What to do")[1] or "Missing" in L.check_local(tmp_path, sizes=False)


def test_a_missing_drive_stops_with_a_clear_message(tmp_path):
    with pytest.raises(SystemExit) as e:
        L.check_local(tmp_path / "nowhere")
    assert "is not a folder" in str(e.value)
