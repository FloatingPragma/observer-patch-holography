"""Check the preparation assumptions and the post-clearance service phase."""

from pathlib import Path
from runpy import run_path
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
C = run_path(str(HERE / "check.py"))
L = C["L"]
DATA = L["load"](HERE.parent / "books.json.gz")


def test(width, rail):
    def trial(state, ids, donor):
        result, log = A["payment"](state, ids, donor)
        return result, {str(u): w for u, w in log.items()}

    plus, ids = A["prepare"](width, 1, rail, False)
    minus, other = A["prepare"](width, -1, rail, False)
    assert ids == other
    names = {i: u for u, i in ids.items()}
    assert names[0] == 0 and names[plus.a.bea] == names[minus.a.bea] == 7

    def changed(a, b):
        return {names[int(j)] for j in np.flatnonzero(a != b)}

    assert changed(plus.hand, minus.hand) == C["SOURCES"] - {2037}
    assert np.array_equal(plus.stock, minus.stock)
    assert not (plus.mask.any() or minus.mask.any())
    residents = {names[int(i)] for i in np.flatnonzero(plus.stock)}
    guide = {u for u in L["GUIDE"] if 45 <= C["radius"](u) <= 5112}
    assert {u for u in residents if 45 <= C["radius"](u) <= 5112} == guide
    for fill in L["FILLS"]:
        ready = [trial(x, ids, fill) for x in (plus, minus)]
        for s in L["S"][int(fill != L["IN"]) :]:
            ends = []
            for t, (state, entry) in zip((1, -1), ready, strict=True):
                key = f"{t}/{rail}/shot"
                expected, capture, tail = DATA["rows"][f"{key}/{fill}/{s}"]
                caught, first = trial(state, ids, s)
                end, signals = trial(caught, ids, 1940)
                assert (entry, first) == (expected, capture)
                assert signals == DATA["heads"][key] | tail
                for field in (
                    "mask",
                    "page",
                    "known",
                    "front",
                    "first",
                    "direct",
                    "offer",
                    "ack",
                ):
                    assert not getattr(end, field).any()
                assert end.settled and end.progress[1] == 2
                ends.append(end)
            a, b = ends
            assert b.progress[0] == a.progress[0] + 2
            assert a.progress[0] % 2 == b.progress[0] % 2
            assert np.array_equal(a.stock, b.stock)
            assert changed(a.hand, b.hand) == C["READY"]
            for u in guide:
                i = ids[u]
                assert a.stock[i] == a.credit[i] == a.debit[i] == 1
                assert a.hand[i] == (int(a.words(i)[-1]) + 1) % 3


if __name__ == "__main__":
    assert __debug__
    for width in (2, 3):
        for rail in (0, 1):
            test(width, rail)
    print(
        "All 14 circulation pairs at both widths: two changed hands, equal restart parity, no flags."
    )
