"""Verify the paid transport and the conditional phase predictions independently."""

from fractions import Fraction as F
from math import cos, radians
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))


def paid_pair():
    books = PARENT["load"](HERE.parent / "books.json.gz")
    ensembles = PARENT["load"](HERE.parent / "phases.json.gz")
    anchors = PARENT["load"](HERE.parents[1] / "books.json.gz")
    settings = PARENT["G"]["phases"]()
    assert len(settings) == 2466
    p, y = PARENT["P"], PARENT["Y"]
    assert (p, y) == (33363969, 33360896)
    for key, row in books.items():
        PARENT["compare_pricing"](row, anchors[key.split("/")[0] + "/flight"])
        accuracy, pcounts, ycounts = PARENT["phase_survey"](row, ensembles[key], settings)
        cases = row["cases"]
        event = cases["real"]["tickets"][8]
        assert event[:2] == [p, y] and cases["restocked"] == cases["real"]
        assert not cases["vacant"]["tickets"]
        prices = tuple(F(sum(PARENT["WEIGHTS"].get(u, 0) * n for u, n in counts.items()),
                         len(settings)) for counts in (pcounts, ycounts))
        assert prices == (-1, -3) and prices[0] - prices[1] == 2
        assert accuracy == F(201,274)
    assert len(books) == 4
    return p,y


def distance(turns):
    """Distance to identity on the unit circle, in turns."""
    t = turns % 1
    return min(t, 1 - t)


def roots(y):
    return tuple((y + k) / 3 % 1 for k in range(3))


def phase_checks():
    for y in (F(1,4), F(3,4)):
        relative = [(p - y) % 1 for p in roots(y)]
        assert set(relative) == {F(1,6), F(1,2), F(5,6)}
        assert {3*c % 1 for c in relative} == {F(1,2)}
        assert min(map(distance, relative)) == F(1,6)
        for n, expected in ((144, 3), (368, 1)):
            responses = [F(j,n) for j in range(n) if (3*F(j,n)-y) % 1 == 0]
            assert len(responses) == expected
            if n == 368:
                assert responses == [(-y) % 1]
        # Changing the setting at P, on an actually constant responding charge,
        # can imitate a cubic response at Y. A portable gain witness rejects it.
        wrong_setting = y/3
        assert 3*wrong_setting % 1 == y and wrong_setting != y
    for y in (F(0),F(1,2)):
        assert y in roots(y)
    # Grid verifies the analytic closest-branch and cube identities across
    # a full turn. The geometric proof covers intermediate settings too.
    for i in range(720):
        y = F(i,720)
        candidates = [p-y for p in roots(y)]
        assert min(map(distance,candidates)) == distance(2*y)/3
        assert all((3*c+2*y)%1 == 0 for c in candidates)
        for n in range(1,7):
            assert (len({n*c % 1 for c in candidates}) == 1) == (n % 3 == 0)


def bright_bounds(n, delta, portable, cubic, analyser, v_lo, v_hi, error):
    """Angles in degrees. Return portable lower and 1:3 upper probability.

    Here delta bounds the Y quarter-turn reference error, portable bounds
    d(C,1), and cubic bounds d(AP³,AY) under the respective hypotheses.
    Analyser includes the setting and repeated-command composition errors.
    """
    assert all(x >= 0 for x in (delta,portable,cubic,analyser,error))
    assert 0 < v_lo <= v_hi <= 1 and n in (1,3)
    bright_error = n*portable + analyser
    if n == 1:
        dark_distance = max(0,(180 - 2*delta - cubic)/3 - analyser)
    else:
        dark_distance = max(0,180 - 2*delta - cubic - analyser)
    low_cos = cos(radians(min(180,bright_error)))
    high_cos = cos(radians(dark_distance))
    lower = 0.5 + (v_lo if low_cos >= 0 else v_hi)*low_cos/2 - error
    upper = 0.5 + (v_hi if high_cos >= 0 else v_lo)*high_cos/2 + error
    return max(0,lower),min(1,upper)


def main():
    p,y = paid_pair()
    phase_checks()
    ideal = [bright_bounds(n,0,0,0,0,1,1,0) for n in (1,3)]
    assert all(abs(x-z)<1e-12 for pair,ex in zip(ideal,((1,.75),(1,0))) for x,z in zip(pair,ex))
    for n, offset, expected in ((1,2,(.938,.814)), (3,4,(.928,.096))):
        lo,hi = bright_bounds(n,5,3,9,offset,.90,.98,.01)
        assert abs(lo-expected[0])<.001 and abs(hi-expected[1])<.001
        print(n, "commands, illustrative bounds: portable >=",f"{lo:.4f}","and cubic <=",f"{hi:.4f}")
    print("Verified",p,"to",y,"on four paid preparations; 144/368 give 3/1 candidate roots.")
    deck=json.loads((HERE / "replay.json").read_text())
    assert deck["id"]=="one-drive-two-catches" and deck["rows"]==["OW-01","OW-12"]
    assert all((HERE / f["evidence"]).exists() for f in deck["frames"])


if __name__ == "__main__":
    assert __debug__
    main()
