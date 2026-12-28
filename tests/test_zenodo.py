"""The documents of the Zenodo dataset agree with each other (zenodo/boston-molasses-foam-v1/)."""

from __future__ import annotations

import json
import re
import tomllib
from pathlib import Path

import pytest

DATASET = Path(__file__).parent.parent / "zenodo" / "boston-molasses-foam-v1"
CONFIG = tomllib.loads((DATASET / "dataset.toml").read_text(encoding="utf-8"))
METADATA = json.loads((DATASET / "metadata.json").read_text(encoding="utf-8"))
RUNS = json.loads((DATASET / "run-info.json").read_text(encoding="utf-8"))["runs"]
README = (DATASET / "README.md").read_text(encoding="utf-8")


def table_rows() -> dict[str, list[str]]:
    """Cells of the table of the runs in the README of the record, by archive."""
    rows = {}
    for line in README.splitlines():
        if match := re.match(r"\| `(case-[^`]+)`", line):
            rows[match[1]] = [cell.strip() for cell in line.strip("|").split("|")]
    return rows


def test_every_run_is_archived_and_described() -> None:
    archives = [archive["source"] for archive in CONFIG["archive"]]
    assert len(archives) == len(set(archives)) == 27
    assert list(RUNS) == archives
    assert list(table_rows()) == archives


def test_the_version_is_the_same_everywhere() -> None:
    version = CONFIG["dataset"]["version"]
    assert METADATA["version"] == version
    assert f"Dataset version {version}." in README
    tag = f"dataset-v{version}"
    links = re.findall(r"boston-molasses-foam/(?:tree|blob)/([^/)\s\"]+)",
                       README + json.dumps(METADATA) + (DATASET / "description.html").read_text(encoding="utf-8"))
    assert links and set(links) == {tag}


def test_the_record_names_the_repository() -> None:
    # The field "Repository URL" of the web form
    assert METADATA["custom"] == {"code:codeRepository": CONFIG["dataset"]["repository"]}


def test_the_text_of_the_gpl_is_on_the_record() -> None:
    extra = CONFIG["documents"]["extra"]
    assert list(extra) == ["LICENSE-GPL-3.0.txt"]
    text = (DATASET / extra["LICENSE-GPL-3.0.txt"]).read_text(encoding="utf-8")
    assert text.split("\n")[:2] == [" " * 20 + "GNU GENERAL PUBLIC LICENSE", " " * 23 + "Version 3, 29 June 2007"]
    assert "END OF TERMS AND CONDITIONS" in text
    description = (DATASET / "description.html").read_text(encoding="utf-8")
    for document in (README[README.index("## License"):], description):
        assert "GPL-3.0-or-later" in document and "LICENSE-GPL-3.0.txt" in document


@pytest.mark.parametrize("name", RUNS)
def test_the_table_of_the_runs_gives_the_values_of_run_info(name: str) -> None:
    run = RUNS[name]
    _, mu0, cells, times, day, cpu, revision = table_rows()[name]
    assert float(mu0) == run["mu0_Pa_s"]
    assert [int(n) for n in cells.split("×")] == run["cells_xy"]
    assert [float(t) for t in times.split("/")] == [run["end_time_s"], run["write_interval_s"]]
    assert day == run["started_utc"][:10]
    assert int(cpu.replace(",", "")) == round(run["cpu_time_s"])
    # A star marks a run that recorded no revision
    commit = run["revision"] or run["inputs_match_revision"]
    assert revision == f"`{commit[:7]}`" + ("" if run["revision"] else " *")
    assert run["written_times"] == round(run["end_time_s"] / run["write_interval_s"]) + 1
