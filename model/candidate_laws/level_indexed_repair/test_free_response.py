"""Reproduce the receipt-only comparison, including the indistinguishable controls."""

from ast import literal_eval
from pathlib import Path
import subprocess
import sys


HERE = Path(__file__).parent / "experiments/free_response"


def isolated(reader):
    return subprocess.check_output(
        [sys.executable, "-IBS", str(HERE / reader)], text=True
    ).splitlines()


def test_books_collisions_and_clock():
    clean, collisions, races = map(literal_eval, isolated("read.py"))
    assert clean == dict(full=1248, repurchase=624, vacant=48, late=72,
                         source=1872, station=1872)
    assert collisions == {(0, 1): 62, (0, 2): 12, (1, 1): 74}
    assert races == dict(identical=36, shifted=15)


def test_minimum_and_counterexamples():
    assert isolated("limits.py") == ["Successful five-mark placements: 81"]
