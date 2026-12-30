"""Fit an affine clock to recorded third-port payments with all three science clocks frozen."""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from functools import total_ordering
from itertools import product
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[6]
GRAVITY = EXPERIMENTS / "source_cone_geometry/free_release/clock_ruler"
FIT = run_path(str(GRAVITY / "transfer.py"))
THIRD = run_path(str(HERE.parent / "read.py"))
PREFIX = FIT["PREFIX"]
# d is the gravity group's proposed H-X transit, sqrt(95/96)/8.
D2 = F(95, 96 * 64)


@total_ordering
@dataclass(frozen=True)
class Value:
    """An exact affine number a+b*d for comparing the sharp endpoints."""

    a: F = F(0)
    b: F = F(0)

    def __sub__(self, other):
        return Value(self.a - other.a, self.b - other.b)

    def __truediv__(self, n):
        return Value(self.a / n, self.b / n)

    def __lt__(self, other):
        a, b = (self - other).a, (self - other).b
        if a == 0:
            return b < 0
        if b == 0 or (a < 0) == (b < 0):
            return a < 0
        return (a * a > b * b * D2) if a < 0 else (b * b * D2 > a * a)

    def __str__(self):
        return f"{self.a}+({self.b})d" if self.b else str(self.a)


def interval(bounds):
    """Eliminate one common phase; keep its open bounds for the period."""
    low = Value()
    high = None
    lower, upper = bounds
    witnesses = [None, None]
    for left, right in product(lower, upper):
        a, n, *_ = left
        b, m, *_ = right
        scale = m - n
        gap = b - a
        if scale == 0:
            if gap <= Value():
                return low, high, (left, right), witnesses
        elif scale > 0:
            limit = gap / scale
            if high is None or limit < high:
                high, witnesses[1] = limit, (left, right)
        else:
            if gap / scale > low:
                low, witnesses[0] = gap / scale, (left, right)
    return low, high, None, witnesses


def limits(bounds):
    low, high, bad, _ = interval(bounds)
    return (low, high) if bad is None and (high is None or low < high) else None


def common(groups):
    """Each group has one phase; all groups share one period."""
    fits = [
        limits((sum((g[0] for g in rows), []), sum((g[1] for g in rows), [])))
        for rows in groups
    ]
    if any(v is None for v in fits):
        return None
    low = max(v[0] for v in fits)
    tops = [v[1] for v in fits if v[1] is not None]
    high = min(tops) if tops else None
    return (low, high) if high is None or low < high else None


def instrument(arm, app, leg, panel, partial):
    h, t, x, m = (app[k] for k in ("h", "t", "x", "m"))
    edge = (h, t if leg == "T" else x)
    chart = panel["roster"]
    trial = panel["trials"][arm]
    run = app["trials"][leg + "5/mixed"]
    bare = app["trials"][leg + "5/bare"]["cuts"][:1]
    trimmed, _, _ = THIRD["read_trial"](arm, panel, leg + "5/mixed")
    assert trimmed[0] == {} and trimmed[1] == bare[0]["words"]
    original = FIT["constraints"](bare, chart, edge, trial["formation"], (h, t, x), arm)
    assert all(Value(a, F(b)) > Value() for a, b in original)
    rows = [{"words": trial["formation"]}, *run["cuts"][:2]]
    _, _, topo, parents, _ = PREFIX["R"]["clock_order"](rows, chart, edge)
    site, payments, _ = PREFIX["streams"](rows, chart, edge)
    fixed, motor, ticks = {}, {}, Counter()
    labels = {}
    prior_x = sum(b % 8 >= 3 for b in bytes.fromhex(trial["formation"].get(str(x), "")))
    assert prior_x == (arm == "C3")
    k = len(run["ledger"]) // 3
    for node, (u, ticket, received, _) in site.items():
        if not received or u not in (h, t, x):
            continue
        if u == h and ticket[1:3] == (m, h) and ticks[m] < k:
            motor[node] = ticks[m]
            ticks[m] += 1
            continue
        ticks[u] += 1
        if u == h:
            date = F(ticks[u])
        elif u == t and arm != "C3":
            date = F(-57, 32) + F(21, 16) * ticks[u]
        else:
            date = F(1, 16) + F(3, 4) * (ticks[u] - (prior_x if u == x else 0))
        fixed[node] = Value(date)
        labels[node] = (
            f"{dict(zip((h, t, x), 'HTX'))[u]}{ticks[u] - (prior_x if u == x else 0)}"
        )
    assert len(motor) == (3 if leg == "T" else 2 if arm == "C3" else 4)
    for station in (h, t, x):
        science_words = bytes.fromhex(bare[0]["words"].get(str(station), ""))
        formation_words = bytes.fromhex(trial["formation"].get(str(station), ""))
        assert ticks[station] == sum(
            b % 8 >= 3 for b in science_words + formation_words
        )

    replies = FIT["RADAR"]["echo_tickets"]([rows[2]], chart, edge)
    assert len(replies) == 2
    for frame, u, v, j in replies:
        halves = payments[(frame + 2, u, v, j)]
        send, recv = halves["send"][0], halves["receive"][0]
        labels[send] = "issue to " + labels[recv]
        fixed[send] = fixed[recv] - (
            Value(F(1, 8)) if leg == "T" else Value(F(0), F(1))
        )
    # Construct full datings at both endpoints of a rational bracket around d.
    # All dates depend affinely on d, so interpolation gives one at the exact
    # square root as well. The chosen gaps are common to all six demonstrations.
    gaps = (F(23, 16), F(5, 32), F(5, 32))
    phase = F(-1, 2) if arm == "C3" else F(-2, 3)
    for transit in FIT["BRACKET"]:
        dated = {node: val.a + val.b * transit for node, val in fixed.items()}
        PREFIX["R"]["extend_dates"](topo, parents, dated)
        dated.update({node: phase + sum(gaps[:index]) for node, index in motor.items()})
        PREFIX["R"]["extend_dates"](topo, parents, dated)

    # Preserve all causal predecessors. For the H-only comparison use H's
    # actual local journal, keeping the same dates on its identified events.
    if partial:
        topo = [u for u in site if site[u][0] == h]
        parents = {k: ([] if i == 0 else [topo[i - 1]]) for i, k in enumerate(topo)}
    earlier, lower, upper = {}, [], []
    for node in topo:
        past = set()
        for other in parents[node]:
            past.update(earlier[other])
            if other in fixed or other in motor:
                past.add(other)
        earlier[node] = past
        for other in past:
            if node in motor and other in fixed:
                lower.append((fixed[other], motor[node], labels[other], leg))
            elif other in motor and node in fixed:
                upper.append((fixed[node], motor[other], labels[node], leg))
            elif other in fixed and node in fixed:
                assert fixed[other] < fixed[node], (arm, leg, site[other], site[node])
            elif node in motor and other in motor:
                assert motor[other] < motor[node]
    return lower, upper


def main():
    panels = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    assert panels["14"] == panels["18"]
    for width, panel in panels.items():
        for partial in (True, False):
            groups = {}
            for arm, trial in panel["trials"].items():
                for leg in ("T", "X"):
                    groups[arm, leg] = instrument(
                        arm, trial["continuation"], leg, panel, partial
                    )
            per_arm = [
                [groups[arm, "T"], groups[arm, "X"]]
                for arm in ("C3", "blank", "direct")
            ]
            fresh = common([[v] for v in groups.values()])
            if partial:
                assert fresh == (Value(F(5, 32)), Value(F(3, 16), F(1)))
            else:
                assert fresh is None
            assert common(per_arm) is None and common([list(groups.values())]) is None
            assert limits(groups["C3", "T"]) == (Value(F(5, 32)), Value(F(21, 16)))
            assert limits(groups["C3", "X"]) == (Value(), None)
            for arm in ("blank", "direct"):
                assert limits(groups[arm, "T"]) == (Value(), Value(F(51, 32)))
                lower, upper = groups[arm, "X"]
                if partial:
                    assert limits((lower, upper)) == (
                        Value(F(1, 16), F(1, 3)),
                        Value(F(3, 16), F(1)),
                    )
                else:
                    assert limits((lower, upper)) is None
                    assert (Value(F(-15, 32)), 0, "T1", "X") in upper
                    assert (Value(F(13, 16), F(-1)), 1, "issue to X1", "X") in lower
                    assert (Value(F(1)), 2, "H1", "X") in upper
                    lo, hi, bad, _ = interval((lower, upper))
                    assert (
                        bad is None
                        and lo == Value(F(41, 32), F(-1))
                        and hi == Value(F(3, 16), F(1))
                    )
                # A common absolute third motor tick across arms cannot occur
                # on both sides of the frozen date H1 = 1.
                assert (Value(F(1)), 2, "H1", "T") in groups["C3", "T"][0]
                assert (Value(F(1)), 2, "H1", "T") in groups[arm, "T"][1]
            print(
                f"Collar {width}, {'H book alone' if partial else 'full causal order'}: "
                f"independent-phase common period {tuple(map(str, fresh)) if fresh else 'infeasible'}; "
                "fixed science dates and common irregular-gap witness verified."
            )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
