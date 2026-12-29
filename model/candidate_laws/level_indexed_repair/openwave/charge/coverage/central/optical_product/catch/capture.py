"""Measure the catch after a common priming grant, with a paid B→D control."""

from dataclasses import replace
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "parity_acquire.py"))
EXP, LAB, D, X, B, survey = (TEST[k] for k in ("EXP", "LAB", "D", "X", "B", "survey"))
DRIVE = EXP["DRIVE"]


def comparison(width, sense, *, held=False):
    results = {}
    for key in ("matched", "unmatched", "direct"):
        mesh, ids, starts = DRIVE["mount"](width, sense, "capture", "V-first")
        assert mesh.stock[ids[D]] == mesh.stock[ids[X]] == 0
        if key != "unmatched":
            hand = mesh.hand.copy()
            hand[ids[D]] = LAB["peers"](D).index(B)
            mesh = replace(mesh, hand=hand)
        cold = LAB["SP"]["Settlement"](mesh).advance()
        assert cold.settled and not LAB["book"](cold)
        funds = [ids[u] for u in starts]
        bank = LAB["reserve"](cold, funds)
        LAB["admit"](bank, funds)
        before = LAB["book"](bank)
        path = DRIVE["READ"]["path_of"](before, starts[0])
        raw = EXP["EXP"]["RIG"]["serialize"](before, path)
        assert path[-2:] == [B, D] and bank.settled
        assert (
            raw
            == EXP["RIG"]["OPTICAL"]["trials"][f"{sense}/flight"]["prefixes"]["at_D"]
        )
        if key == "direct":
            bank = LAB["reserve"](bank, [ids[X]])
            LAB["admit"](bank, [ids[X]])
        assert bank.settled and LAB["book"](bank) == before
        results[key] = survey(bank, ids, controls=True, held=held)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = comparison(3, 1)
    for width, sense in ((4, -1), (3, -1), (4, 1)):
        assert data == comparison(width, sense)
    path = HERE / "capture.json"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n"
    if sys.argv[1:] and not path.exists():
        with path.open("x") as stream:
            stream.write(raw)
    assert path.read_text() == raw
    print(
        "Matched, unmatched and direct challenges on both stopped flights and collars agree."
    )
