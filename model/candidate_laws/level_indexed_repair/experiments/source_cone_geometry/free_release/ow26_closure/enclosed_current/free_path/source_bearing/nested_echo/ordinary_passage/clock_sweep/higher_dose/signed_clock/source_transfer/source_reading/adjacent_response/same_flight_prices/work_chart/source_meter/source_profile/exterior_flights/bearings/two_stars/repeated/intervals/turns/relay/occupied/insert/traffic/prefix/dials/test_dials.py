"""Audit the phase comparison using the stored U51 journals."""
from collections import Counter
from copy import deepcopy
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

import pytest

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def test_native_reports_and_bounds():
    R["check"]()


def test_published_counts():
    archive = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    panel = next(iter(archive["panels"].values()))
    rows = Counter()
    for run in panel["runs"]:
        books = {int(u): archive["objects"][k] for u, k in run["books"].items()}
        local, phase, _ = R["forecast"](books[104])
        sign = R["observed"](books)
        first, last = (227, 141) if sign > 0 else (141, 227)
        rows[phase, local, first, "Yes" if sign else "No", last] += 1
    table = (HERE / "README.md").read_text(encoding="utf-8").splitlines()
    assert [s for s in table if s.startswith(("| 0 ", "| 1 ", "| 2 "))] == [
        "| " + " | ".join(map(str, (*k, n))) + " |" for k, n in sorted(rows.items())
    ]


def test_origins_and_reading_cut():
    archive = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    panel = next(iter(archive["panels"].values()))
    keys = {run["books"]["104"] for run in panel["runs"]}
    for key in keys:
        history = deepcopy(archive["objects"][key])
        expected = R["forecast"](history)
        for t in history:
            t["clock"]["credit"] += 13
            if t["kind"] == "credit":
                t["latestForeignCredit"] += 17
        with pytest.raises(ValueError, match="closing issue"):
            R["forecast"](history[:-1])
        assert R["forecast"](history + [{"kind": "credit"}]) == expected


def test_contact_mismatch_fails():
    archive = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    run = next(iter(archive["panels"].values()))["runs"][0]
    books = {int(u): archive["objects"][k] for u, k in run["books"].items()}
    report = R["delivery"](books, 141, 180, 23)[1]
    report["contact"][2] += 1
    with pytest.raises(ValueError):
        R["observed"](books)
