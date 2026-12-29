"""Compare a single exterior report with its extended, witnessed journal."""

from collections import Counter
from fractions import Fraction as F
from math import isclose, log
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PAGES = run_path(str(HERE.parent / "read.py"))


def entropy(probs):
    return -sum(p * log(p) for p in probs.values() if p)


def relative(p, r):
    return sum(x * log(x / r[key]) for key, x in p.items() if x)


def weights(q):
    return {
        arm: (q if arm[0] == arm[1] else 1 - q) / 2 for arm in ("00", "01", "10", "11")
    }


def mean(p, r):
    return {key: (p.get(key, 0) + r.get(key, 0)) / 2 for key in p.keys() | r.keys()}


def experiment():
    source = PAGES["load"](HERE.parents[1] / "books.json.gz")["2"]
    aperture = PAGES["load"](HERE.parents[1] / "aperture/books.json.gz")["2"]
    panels = PAGES["load"](HERE.parent / "books.json.gz")
    controls = PAGES["load"](HERE.parent / "held.json.gz")
    outcomes = {}
    for width, panel in panels.items():
        results = PAGES["infer"](panel, controls[width], source, aperture)
        for mode, shot_key in (("both", "flights"), ("guard", "guard_shots")):
            for arm, (_local, pages, _sender) in results[mode].items():
                # Pages arrived on W's first receipt. Count the later single
                # releases with at least one W receipt per paid archive.
                count = sum(n > 0 for n, _ in controls[width][shot_key][arm]["shots"])
                outcomes[width, mode, arm] = (tuple(tuple(p) for p in pages), count)
    assert {v[1] for v in outcomes.values()} == {11, 12}

    def distribution(q, mode="both", narrow=F(1, 2)):
        # Choice of the collar mixture is declared. "arm-specific" is a
        # control with a different conditional entropy in the two sectors.
        joint = Counter()
        for arm, p in weights(q).items():
            rate = (
                (F(1, 2) if arm[0] == arm[1] else F(1, 4))
                if narrow == "arm-specific"
                else narrow
            )
            for width, pw in (("3", rate), ("5", 1 - rate)):
                if pw * p:
                    joint[outcomes[width, mode, arm]] += pw * p
        assert sum(joint.values()) == 1
        return joint

    low, mid, high = F(1, 4), F(1, 2), F(3, 4)
    expected = entropy(weights(mid)) - entropy(weights(low))
    slope_changes = []
    for rate in (F(0), F(1, 2), F(1), "arm-specific"):
        lo, center, hi = (distribution(q, narrow=rate) for q in (low, mid, high))
        assert center == mean(lo, hi)
        assert isclose((relative(lo, center) + relative(hi, center)) / 2, expected)
        # Any fixed readout attached to one record is linear in this distribution.
        for key in center:
            assert center[key] == (lo.get(key, 0) + hi.get(key, 0)) / 2
        assert isclose(entropy(center) - (entropy(lo) + entropy(hi)) / 2, expected)
        assert isclose(relative(center, hi), relative(weights(mid), weights(high)))
        for block in source["blocks"]:
            q = F(sum(s[0] == s[1] for s in block), len(block))
            assert all(
                F(block.count(s), len(block)) == p for s, p in weights(q).items()
            )
            assert isclose(
                relative(distribution(q, narrow=rate), hi),
                relative(weights(q), weights(high)),
                abs_tol=1e-14,
            )
        slope_changes.append(entropy(center) - entropy(hi))
    assert not isclose(slope_changes[0], slope_changes[-1])
    lo, hi = (distribution(q, "guard") for q in (low, high))
    assert lo == hi
    # Deliberately use different collar distributions at the two endpoints.
    lo, hi = distribution(low, narrow=F(1, 4)), distribution(high, narrow=F(3, 4))
    excess = entropy(mean(lo, hi)) - (entropy(lo) + entropy(hi)) / 2
    assert excess > expected
    print(
        f"Extended reading and first pages: midpoint excess {expected:.9f} nats; D(mid || high) {relative(weights(mid), weights(high)):.9f}."
    )
    print(
        f"One-sided entropy change {slope_changes[0]:.9f} or {slope_changes[-1]:.9f} with different fixed conditional mixtures."
    )
    print(
        f"Guarded report contrast zero at equal collar mix. With changing collar mixture, full excess {excess:.9f} nats."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    experiment()
