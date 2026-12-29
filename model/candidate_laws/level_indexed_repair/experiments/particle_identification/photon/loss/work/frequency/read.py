"""Test a common energy per raw receiver frequency against one matched capture."""

from fractions import Fraction as F
from math import factorial
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PHOTON = HERE.parents[2]
RES = runpy.run_path(str(PHOTON / "resonance/read.py"))
METER = runpy.run_path(str(HERE.parent / "read.py"))
load = RES["load"]


def series(terms):
    """Enclose an alternating expansion between two consecutive partial sums."""
    subtotal = sum(terms[:-1])
    return sorted((subtotal, subtotal + terms[-1]))


def atan(x):
    assert 0 < x < 1
    return series([(-1)**k * x**(2*k+1) / (2*k+1) for k in range(46)])


def angular_rate(x, y, half, pi):
    # Both x and -y are positive. atan on this quadrant is monotone.
    lower = atan((-y-half) / (x+half))[0] / (2*pi[1])
    upper = atan((-y+half) / (x-half))[1] / (2*pi[0])
    return lower, upper


def trig(x, sine):
    assert 0 < x < 1
    return series([(-1)**k * x**(2*k+sine) / factorial(2*k+sine) for k in range(12)])


def same_flight():
    res = load(PHOTON / "resonance/books.json.gz")
    original, _ = RES["work_prices"]()
    capture = res["cases"]["flight/0"]["capture"]
    assert capture == original["cases"]["flight/2/1/2/0"]["capture"]
    works = load(HERE.parent / "books.json.gz")
    gates = load(HERE.parents[1] / "books.json.gz")
    matched = 0
    for key, row in gates["cases"].items():
        _, switches, source = key.split("/")
        if source != "one" or switches[0] != "1":
            continue
        suffix = {u: w[len(row["control"].get(u, "")):] for u, w in row["science"].items()
                  if w != row["control"].get(u, "")}
        assert all(row["science"].get(u, "").startswith(w) for u, w in row["control"].items())
        assert suffix == capture
        for words, rosters in ((suffix, gates["rosters"]), (capture, res["rosters"])):
            paid = RES["paired"](words, rosters)
            assert paid.total() == 16 and paid[1940, 2035] == paid[417, 160] == 1
        def task(source_key, m):
            return METER["read_tasks"](works["cases"][source_key][str(m)], works["rosters"], m)
        blank = key.rsplit("/", 1)[0] + "/dark"
        assert [task(blank, m) - task(key, m) for m in METER["METERS"]] == [0, 0, 1, 0, 0]
        matched += 1
    assert matched == 8
    assert res["cases"]["flight/0"]["reports"] == res["cases"]["replacement/0"]["reports"]
    return matched


def main():
    RES["verify"]()  # Includes the real 1601 threshold bits at both selected dwells.
    matched = same_flight()
    a, b = atan(F(1, 5)), atan(F(1, 239))
    pi = (16*a[0] - 4*b[1], 16*a[1] - 4*b[0])
    assert 3 < pi[0] < pi[1] < F(22, 7)
    half = F(1, 2 * RES["GAIN"])
    f = F(19274288, 10**9)  # Candidate single-frequency receiver, turns per supplied dwell.
    rates = {}
    for dwell in (4, 5):
        x, y, _ = RES["calibrated"](dwell)
        rates[dwell] = angular_rate(x, y, half, pi)
        lo, hi = (2*p*f*dwell for p in pi)
        assert x-half < trig(hi, 0)[0] <= trig(lo, 0)[1] < x+half
        assert -y-half < trig(lo, 1)[0] <= trig(hi, 1)[1] < -y+half
        assert rates[dwell][0] < dwell*f < rates[dwell][1]
    l4, u4 = rates[4]
    l5, u5 = rates[5]
    assert 0 < l4 < u4 < l5 < u5 < F(1, 2)
    circular = (l5 - u4) / 2
    error = (l5 - u4) / (l5 + u4)
    assert circular > F("0.0096371260") and error > F("0.11111090")
    assert -F(1, 2) < 5*l4-4*u5 < 5*u4-4*l5 < F(1, 2)
    print(f"{matched} work settings match every flight word after commissioning.")
    for dwell, (lo, hi) in rates.items():
        print(f"{dwell} dwells: principal rate [{float(lo):.12f}, {float(hi):.12f}] turns/credit (rounded).")
    print("Certified lower bounds: 0.0096371260 turn/credit, 0.11111090 unit of work.")
    print("One common line fitting both receiver calibrations:", f, "turns/dwell, modulo one.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
