"""Accord evaluation must remain reproducible and keep each archived event paired."""

import gzip
import json

import pytest

from . import evaluate_law as evaluation, history


def test_accord_scorecard():
    report = evaluation.evaluate()
    assert (report["candidate"], report["schema"]) == (
        "accord",
        "oph.law_evaluation.v2",
    )
    assert all(check["status"] == "pass" for check in report["checks"].values())
    rows = [row for g in report["requirements"] for row in g["criteria"]]
    assert len(rows) == 53 and all(row["evidence"] for row in rows)
    assert all(r["row_review"]["assessed"] for r in rows if r["id"].startswith("OW-"))
    for path, text in evaluation.outputs(report).items():
        assert path.read_text(encoding="utf-8") == text


def test_missing_shared_answer_fails():
    with gzip.open(history.HERE / "observer0.json.gz") as source:
        pages = json.load(source)["result"]["delivered"]
    pages[0]["records"][0]["mark"][0] ^= 1
    with pytest.raises(AssertionError):
        history.check(pages)
