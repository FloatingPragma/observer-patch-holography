"""Bind Fold's finite Lean boundary packet to the cell and its working charts."""

import ast
from itertools import combinations
from pathlib import Path
import re

import pytest

from model.candidate_laws.fold import frames
from model.executable_model import carrier

SOURCE = Path(__file__).with_name("Cell.lean")
LEAN = SOURCE.parents[4] / "Lean"


def literal(text, name):
    """Read one literal list or nested Lean vector, retaining its order."""
    expr = re.search(
        rf"^def {name} : [^\n]*?:=\s*(!?\[.+?\])\n(?=def |\n)",
        text,
        re.M | re.S,
    )
    if not expr:
        raise ValueError(f"Missing literal {name}")
    return ast.literal_eval(expr[1].replace("!", ""))


def check_packet(text):
    label = tuple(literal(text, "label"))
    assert label == frames.lean and sorted(label) == list(range(12))
    assert tuple(literal(text, "unlabel")) == tuple(map(label.index, range(12)))
    assert tuple(literal(text, "opposite")) == frames.opposite
    seams = tuple(literal(text, "seams"))
    assert seams == carrier.CELL_SEAMS == tuple(carrier.cell().seams)
    native = literal(text, "faces")
    assert tuple(tuple(label[i] for i in face) for face in native) == frames.faces
    assert tuple(map(tuple, literal(text, "rings"))) == frames.R
    return native


def test_boundary_packet():
    native = check_packet(SOURCE.read_text())
    oriented = {face[k:] + face[:k] for face in native for k in range(3)}
    # Compare independently with both Lean sources imported by the certificate.
    core = (LEAN / "ObserverPatchHolography/CoreAxioms.lean").read_text()
    assert literal(core, "orientedFaces") == list(frames.faces)
    src = (LEAN / "Screen/PortFrameGram.lean").read_text()
    rows = src.split("def neighbors :", 1)[1].split("/--", 1)[0]
    links = {
        int(i): set(ast.literal_eval(row))
        for i, row in re.findall(r"\|\s*(\d+)\s*=>\s*(\[[\d, ]+\])", rows)
    }
    assert len(links) == 12
    for i, row in enumerate(frames.R):
        assert len(row) == len(set(row)) == 5
        assert {frames.lean[j] for j in row} == links[frames.lean[i]]
        assert all(
            (i, j, k) in oriented for j, k in zip(row, row[1:] + row[:1], strict=True)
        )
    assert len(set(frames.turns)) == 60
    for g in frames.turns:
        assert {tuple(g[i] for i in f) for f in oriented} == oriented


def test_marked_gateways():
    for marked in range(12):
        for others in combinations([j for j in range(12) if j != marked], 2):
            turn = frames.frame(marked, others)
            assert turn in frames.turns and turn[marked] == 0
            assert frames.frame(marked, others[::-1]) == turn


@pytest.mark.parametrize(
    "original,changed",
    [
        ("(0, 1, 7)", "(0, 7, 1)"),
        ("![1, 7, 10, 11, 5]", "![1, 5, 11, 10, 7]"),
        ("![0, 1, 10, 11", "![1, 0, 10, 11"),
        ("(0, 1), (0, 5)", "(0, 2), (0, 5)"),
    ],
    ids=["reflected-face", "reversed-ring", "transposed-labels", "moved-seam"],
)
def test_packet_corruption(original, changed):
    text = SOURCE.read_text()
    assert original in text
    with pytest.raises(AssertionError):
        check_packet(text.replace(original, changed, 1))
