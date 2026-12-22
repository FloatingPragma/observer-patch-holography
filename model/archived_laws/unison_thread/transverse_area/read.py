"""Conditional transverse bounds on isolated motion from close to close."""

from collections import Counter
from fractions import Fraction as Q
import json

from . import cycles, paths
from .paths import UNIT
from ..compass import archive
from ..ranging import packet

ERR = Q(1, 1000)


def codes(path):
    _, _, p, end, through, arc_hi = path
    # arc_hi = sum of ceil(theta * UNIT) + 1 per transfer.
    return dict(
        endpoint=end, chord=through, shell=arc_hi - 3 * (len(p) - 1), upper=arc_hi
    )


def exposure(cycle):
    """Count possible rate errors after telescoping offsets by station."""
    return sum(abs(cycle[j - 1][0] + 1 - e[0]) for j, e in enumerate(cycle))


def exact(rows, mode):
    costs = [codes(row)[mode] for row in rows]
    check = cycles.certificate(rows, costs, small=mode == "upper")
    if not check:
        return None
    idx, m, _ = check
    seq = [rows[i] for i in idx]
    total = sum(costs[i] for i in idx)
    if Q(total, len(seq)) != m:
        raise ValueError("wrong certificate")
    return dict(
        weight=total,
        steps=len(seq),
        span=exposure(seq),
        angles=len(seq) if mode == "endpoint" else sum(len(row[2]) - 1 for row in seq),
        cycle=[list(e[:2]) + [list(e[2])] for e in seq],
    )


def radius(cert, err=Q(0)):
    if not cert:
        return None
    mass = Q(cert["weight"], UNIT) - err * cert["angles"]
    if mass <= 0:
        return None
    return (cert["steps"] + err * cert["span"]) / mass


def slack(upper, cap, err=Q(0)):
    if not upper or cap is None:
        return None
    k = upper["steps"]
    arc = Q(upper["weight"], UNIT) + err * upper["angles"]
    return max(Q(0), (k - err * upper["span"] - cap * arc) / k)


def bound(x, high=True):
    if x is None:
        return None
    scale = 10**6
    return (-((-x * scale) // 1) if high else (x * scale) // 1) / scale


def panel(rows):
    c = {mode: exact(rows, mode) for mode in ["endpoint", "chord", "shell", "upper"]}
    # A short closed reading for a clock-drift control. Retrospective.
    pairs = []
    starts = {(e[0], e[2][0]): e for e in rows}
    if len(starts) != len(rows):
        raise ValueError("duplicate launch")
    for e in rows:
        t, q, p = e[:3]
        if len(p) != 2:
            continue
        nxt = starts.get((t + 1, p[-1]))
        if nxt and nxt[2] == p[::-1]:
            if q != nxt[1]:
                raise ValueError("wrong sign")
            pairs.append((e, nxt))
    if pairs:
        c["bounce"] = exact(min(pairs, key=lambda z: z[0][5]), "upper")
    bounds = {}
    for key, err in (("ideal", Q(0)), ("allowance", ERR)):
        cap = radius(c["chord"], err)
        slack_min = [slack(c[g], cap, err) for g in ("upper", "bounce") if g in c]
        bounds[key] = dict(
            radius_high=[
                bound(radius(c[g], err)) for g in ("endpoint", "chord", "shell")
            ],
            slack_low=bound(max(v for v in slack_min if v is not None), False)
            if any(v is not None for v in slack_min)
            else None,
        )
    return dict(
        n=len(rows),
        returns=sum(int(r[2][0] == r[2][-1]) for r in rows),
        bounces=len(pairs),
        bounds=bounds,
        comparisons=c,
    )


def same_home(rows, key):
    """Retrospective comparisons for the same departure home on 1573002."""
    if key != "L3-1573002":
        return None
    matches = [r for r in rows if (r[0], r[2][0]) in ((32, 507), (35, 507), (36, 505))]
    if len(matches) != 3 or [r[1] for r in matches] != [1, 1, 1]:
        raise ValueError("different match")
    circuit = exact(matches[:1], "chord")
    short = exact(matches[1:], "upper")
    excess = [
        bound(2 * slack(short, radius(circuit, e), e), False) for e in (Q(0), ERR)
    ]
    return dict(first=circuit, second=short, total_excess_low=excess)


def report():
    data = {}
    for key, skipped, rows, ref in paths.extract():
        by = {"all": panel(rows)}
        for g in ("low", "high"):
            labels = set(ref[g]["labels"])
            by[g] = panel([r for r in rows if r[0] in labels])
        out = dict(
            skipped=skipped,
            transfers=dict(sorted(Counter(str(len(r[2]) - 1) for r in rows).items())),
            panels=by,
        )
        if match := same_home(rows, key):
            out["single_home"] = match
        data[key] = out
    return dict(
        plan=archive.digest(paths.HERE / "PLAN.md"),
        contacts=archive.digest(packet.VIEW / "hashes.json"),
        labels=packet.pins()["labels"],
        units=UNIT,
        error=float(ERR),
        starts=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
