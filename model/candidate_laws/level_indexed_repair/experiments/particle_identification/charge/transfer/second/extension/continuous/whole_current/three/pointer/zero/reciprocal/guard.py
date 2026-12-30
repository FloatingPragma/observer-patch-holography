"""Calibrate two nulls on eight sites and deliver the same two physical programmes on nine."""

from functools import reduce
import gzip
import json
from math import gcd, lcm
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
cold = run_path(str(HERE / "read.py"))
decode, subtract, score = (cold[k] for k in ("decode", "subtract", "score"))
x = {"W": 1, "T": -1}
y = {"L": 1, "R": 1, "T": -2}
h = {"R": 1, "T": -1}


def setting(work):
    gx = subtract(work["W"], work["T"])
    gy = subtract(work["LR"], work["TT"])
    gh = subtract(work["R"], work["T"])
    # Solve for a, b in x+a*y+b*h with zero side imbalance and zero at R.
    yx, yy, yh = (score(y, g) for g in (gx, gy, gh))
    rx, ry, rh = (g["R"] for g in (gx, gy, gh))
    determinant = yy * rh - yh * ry
    assert determinant
    a = (yh * rx - yx * rh) / determinant
    b = (ry * yx - yy * rx) / determinant
    weights = {k: x.get(k, 0) + a * y.get(k, 0) + b * h.get(k, 0) for k in "WLRT"}
    scale = lcm(*(v.denominator for v in weights.values()))
    integer = {k: int(scale * v) for k, v in weights.items()}
    assert not sum(integer.values()) and reduce(gcd, integer.values()) == 1
    return integer


def make_programmes(weights, sites):
    # A shared integer pedestal shortens both native runs to a single book cycle.
    # Per site, count the contacts leaving the original eight-worker mount.
    core = {key: sites[key] for key in "CWMJKLRT"}
    original = set(core.values())
    common = {
        k: 678 * sum(v not in original for v in cold["chart"](u))
        for k, u in core.items()
    }
    signed = {k: common[k] + weights.get(k, 0) for k in core}

    def word(doses):
        assert min(doses.values()) >= 0
        return "".join(k * n for k, n in doses.items())

    return {"baseline": word(common), "guard": word(signed)}


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def data_and_ready(case):
    opening = {int(k): v for k, v in case["doors"].items()}
    ready = decode(case, case["setup"], opening, commissioning=True)
    return {k: decode(case, case["shots"][k], ready) for k in cold["standards"]}, ready


def acquire(cases):
    supply = run_path(str(HERE / "acquire.py"))
    prior = cold["prior"]["r"]["load"](HERE.parents[1] / "books.json.gz")
    result = {}
    for name in ("eight", "nine"):
        m = supply["Mount"](name == "nine", "pulse", prior)
        work, ready = data_and_ready(cases[name])
        initial = [ready[u] for u in m.workers]
        out = result[name] = {}
        if name == "eight":
            out["R"], _, _ = m.trial(initial, "R")
            work["R"] = decode(cases[name], out["R"], ready)
            weights = setting(work)
            recipes = make_programmes(weights, m.sites)
        for key, word in recipes.items():
            out[key], _, _ = m.trial(initial, word)
    return result


def check(cases, held):
    assert set(held) == {"eight", "nine"}
    same = None
    for name in ("eight", "nine"):
        c, out = cases[name], held[name]
        work, ready = data_and_ready(c)
        if name == "eight":
            assert set(out) == {"R", "baseline", "guard"} and out["R"]["recipe"] == "R"
            work["R"] = decode(c, out["R"], ready)
            weights = setting(work)
            assert weights == {"W": 569, "L": -475, "R": -10, "T": -84}
            recipes = make_programmes(weights, c["sites"])
        else:
            assert set(out) == {"baseline", "guard"}
        assert all(out[k]["recipe"] == v for k, v in recipes.items())
        assert all(out[k]["repetitions"] == 1 for k in recipes)
        assert len(recipes["guard"]) == len(recipes["baseline"]) == 5424
        direct = subtract(
            decode(c, out["guard"], ready), decode(c, out["baseline"], ready)
        )
        assert direct["R"] == score(y, direct) == 0
        assert score(x, direct) == 309
        if name == "nine":
            assert direct["A"] == 0 and all(same[k] == direct[k] for k in same)
        same = direct
        pooled = {}
        for word in cold["words"]:
            shot = c["shots"][word]
            reverse = score(weights, decode(c, shot, ready))
            forward = sum(direct[k] for k in shot["recipe"])
            assert reverse == forward
            pooled[word] = reverse
        fractions = [
            v / score(x, direct) for v in cold["component_differences"](pooled)
        ]
        assert fractions == cold["targets"]
        print(
            name,
            "unit",
            score(x, direct),
            "R",
            direct["R"],
            "held",
            *map(str, fractions),
        )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"], ["--record"]):
        raise SystemExit(
            "Enable assertions. Use --acquire to rerun the native exposures."
        )
    cases = archive(HERE / "books.json.gz")
    path = HERE / "guard.json.gz"
    if sys.argv[1:]:
        new = acquire(cases)
        raw = json.dumps(new, sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:] == ["--record"]:
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    check(cases, archive(path))
