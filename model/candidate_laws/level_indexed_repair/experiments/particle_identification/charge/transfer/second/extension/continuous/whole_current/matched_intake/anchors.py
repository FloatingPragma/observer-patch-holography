"""Calibrate two inlet-symmetric binary readings on the same positive receipt."""

from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
V, A, B, C = (BASE[k] for k in ("V", "A", "B", "C"))


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def main():
    anchor = load("anchors.json.gz")
    unknown = load("books.json.gz")
    inlets = {
        "direct": [],
        "mixed-returned": [A, B],
        "AA": [A, A],
        "AB": [A, B],
        "BA": [B, A],
        "BB": [B, B],
    }
    for priority in ("0", "1"):
        readings = {}
        for label in ("direct", "mixed-returned", "AA", "AB", "BA", "BB"):
            dataset = anchor if label in ("direct", "mixed-returned") else unknown
            trial = dataset[priority]["two-marks-" + label]
            books, _ = BASE["decode"](trial)
            incoming = [u for u, v, _, _, keep in trial["sales"] if v == V and keep]
            assert trial["grants"].count(V) + len(incoming) == 3
            assert incoming == inlets[label]
            assert trial["release"] == [[V, A, 1, 1], [V, B, 2, 1], [V, C, 3, 1]]
            assert not any(v == C for _, v, *_ in trial["sales"])
            kind, payer, word = books[C][0]
            assert (kind, payer) == ("credit", V) and books[C][1] == (
                "issue",
                32674416,
                word,
            )
            readings[label] = word
        assert readings == {
            "direct": 0,
            "mixed-returned": 3,
            "AA": 1,
            "AB": 3,
            "BA": 3,
            "BB": 2,
        }

        # Operators ask only zero or magnitude three in the source unit.
        allowed = []
        for meter in product((0, 3), repeat=4):
            if meter[readings["direct"]] != 3 or meter[readings["mixed-returned"]] != 0:
                continue
            if meter[readings["AA"]] == meter[readings["BB"]]:
                allowed.append(meter)
        assert allowed == [(3, 0, 0, 0), (3, 3, 3, 0)]
        for meter in allowed:
            assert meter[readings["AB"]] == meter[readings["BA"]] == 0
    print("C at credit one: direct and mixed anchors 0 and 3; repeated inlets 1 and 2.")
    print(
        "Exactly two exchange-symmetric calibrated magnitude readings; either repeated trial separates them."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
