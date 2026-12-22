"""Twin bounds on clean returns from the sealed Thread comparisons."""

from math import sqrt
import json
import numpy as np

from ..seat_clock import clock, independent
from ..seat_reunion import pair


def words(h):
    return clock.sphere._codes(h).reshape(len(h["faces"]), -1, 3)


def backward(row, lab, codes):
    """Begin at detector and undo the routing, without using the route's events."""
    at = row["j"]
    load = 1
    closes = [at]
    moving = []
    for i in reversed(range(row["t"])):
        slot = 2
        moved = False
        while slot >= 0:
            other = int(lab[i, at, slot])
            j = lab[i, other].tolist().index(at)
            w = int(codes[other, i, j])
            (b, a), (y, x) = divmod(w // 9, 3), divmod(w % 9, 3)
            if (
                x != load
                or b > 2
                or x + y != a + b
                or abs(x - y) > 1
                or codes[at, i, slot] != 27 * a + 9 * b + 3 * x + y
                or a == b != 1
            ):
                raise ValueError("unclean or nonreciprocal")
            if abs(a - b) == 2:
                if i + 1 != row["t"] or a != 1 + row["q"]:
                    raise ValueError("wrong release")
            elif a != x:
                if b != x:
                    raise ValueError("transfer mismatch")
                at, slot, a = other, j, b
                moved |= load != 1
            load = a
            slot -= 1
        if load != 1 + row["q"]:
            raise ValueError("lost charge")
        closes.append(at)
        if moved:
            moving.append(i + 1)
    if closes[::-1] != row["closes"] or moving[::-1] != row["moving"]:
        raise ValueError("different route")


def loops(row):
    last = {}
    for j in range(1, row["t"]):
        home = row["closes"][j]
        i = last.get(home, j)
        last[home] = j
        if j - i >= 2:
            m = sum(i < t <= j for t in row["moving"])
            yield dict(
                home=home,
                start=i,
                end=j,
                m=m,
                n=j - i - m,
                path=row["closes"][i : j + 1],
                origin=row["origin"],
                q=row["q"],
            )


class UnitSquare(clock.Test):
    """Forbid a centre outside the box and prune only wholly exterior boxes."""

    def loss(self, points, radii):
        value, bound = super().loss(points, radii)
        value[np.any(points > 1, axis=1)] = np.inf
        bound[np.any(points - radii > 1, axis=1)] = np.inf
        return value, bound

    def project(self, cut):
        self.cuts = cut
        out = self.enclose()
        for field in ("moving", "rest"):
            out[field][1] = min(out[field][1], 1.0)
        return out


def split(r, loop, rates):
    """Realize one positive radius at an actual intermediate close on two straight legs."""
    i, j = loop["start"], loop["end"]
    D = j - i
    rates = [rates[int(t not in r["moving"])] for t in range(i + 1, j + 1)]
    total = sum(rates)
    k = min(range(1, D), key=lambda k: abs(sum(rates[:k]) * 2 - total))
    a, b = sum(rates[:k]), sum(rates[k:])
    u = (D * D + a * a - b * b) / (2 * D)
    radius2 = u * u - a * a
    if not (0 < u < D and radius2 > 0 and abs((D - u) ** 2 - b * b - radius2) < 1e-10):
        raise ValueError("no two-leg witness")
    return dict(
        close=i + k, duration=[a, b], coordinate=[u, D - u], radius=sqrt(radius2)
    )


def hand(key, h, tape, y, rows, loop, r):
    seqs = clock.forecast.transforms(h, tape, rows)
    poly = [clock.polynomial(row, seq) for row, seq in zip(rows, seqs, strict=True)]
    signs = np.array([y[r["t"] - 1, r["j"]] for r in rows])
    model = clock.Response(rows, poly)
    test = clock.Test(model, signs, rows, key)
    # Replace the previous radar objective completely. Squared hand duration.
    test.cuts = np.array([[loop["m"], loop["n"]]], float)
    result = dict(
        fixed=test.enclose(True),
        joint=test.enclose(),
        all_inertial=UnitSquare(model, signs, rows, key).project(test.cuts),
    )
    alternatives = [[0.95, 1.0], [1.0, 0.95]]
    points = np.array(
        [[1.0, 1.0]] + [item["witness"] for item in result.values()] + alternatives
    )
    p = independent.probabilities(h, tape, rows, points)
    if np.max(abs(p - model.evaluate(points)[0])) > clock.PAD:
        raise ValueError("different hand forecasts")
    scores = np.log(np.where(signs[:, None] > 0, p, 1 - p)).sum(0)
    D = loop["end"] - loop["start"]
    for i, item in enumerate(result.values(), 1):
        loss = float(scores[0] - scores[i])
        if loss > clock.LIMIT or item["budget"][1] > D**2:
            raise ValueError("witness not feasible")
        item["direct_log_ratio"] = loss
        item["split"] = split(r, loop, item["witness"])
        item["duration"] = [sqrt(b) for b in item.pop("budget")]
        item["max_radius"] = [sqrt(D**2 - b**2) / 2 for b in reversed(item["duration"])]
    result["five_percent"] = [
        dict(rates=sr, direct_log_ratio=float(scores[0] - a))
        for sr, a in zip(alternatives, scores[-2:], strict=True)
    ]
    return result


def read(key):
    h, tape, y = clock.read(key)
    rows = [r for r in clock.routes(h, tape["lab"]) if not r["ambiguous"]]
    codes = words(h)
    for r in rows:
        backward(r, tape["lab"], codes)
    all_loops = [w for r in rows for w in loops(r)]
    best = min(
        all_loops, key=lambda w: (w["start"] - w["end"], w["origin"], w["start"])
    )
    r = next(r for r in rows if r["origin"] == best["origin"])
    pure = next(w for w in loops(r) if w["n"] == 0)
    wait = next(
        t
        for t in range(best["start"] + 1, best["end"] + 1)
        if t not in r["moving"] and r["closes"][t] == r["closes"][t - 1]
    )
    return dict(
        pure=pure,
        wait=[r["closes"][wait], wait - 1, wait],
        cohort=len(rows),
        loops=len(all_loops),
        paths=len(set(w["origin"] for w in all_loops)),
        all_moving=sum(w["n"] == 0 for w in all_loops),
        best=best,
        release=[r["j"], r["t"], int(y[r["t"] - 1, r["j"]])],
        projection=hand(key, h, tape, y, rows, best, r),
    )


def paired():
    home = 541
    out = {}
    views = []
    for tag, (h, t, y) in zip(("00", "10"), pair.pair(), strict=True):
        lab = t["lab"]
        code = words(h)
        (r,) = [r for r in clock.routes(h, lab) if r["origin"] == 1194]
        backward(r, lab, code)
        (loop,) = [w for w in loops(r) if w["home"] == home]
        edge = clock.memory.chart(h)[2][home]
        views.append(
            dict(
                lo=t["lo"][:, edge],
                hi=t["hi"][:, edge],
                peer=lab[:, home],
                word=code[home],
                sign=y[:, home : home + 1],
            )
        )
        p = float(independent.probabilities(h, t, [r], [[1.0, 1.0]])[0, 0])
        (seq,) = clock.forecast.transforms(h, t, [r])
        p2 = clock.Response([r], [clock.polynomial(r, seq)]).evaluate([[1.0, 1.0]])[0]
        if abs(p2.item() - p) > clock.PAD:
            raise ValueError("disagreeing paired forecasts")
        out[tag] = dict(
            loop=loop,
            release=[r["j"], r["t"], int(y[r["t"] - 1, r["j"]])],
            plus=p,
            edge_1796=[e for e in r["events"] if e[0] == 21][-1],
            return_peers=lab[21, home].tolist(),
            return_words=code[home, 21].tolist(),
        )
    out["first_difference"] = {}
    for name, v in views[0].items():
        idx = np.flatnonzero(np.any(v != views[1][name], axis=1))
        out["first_difference"][name] = int(idx[0] + 1) if idx.size else None
    return out


if __name__ == "__main__":
    print(
        json.dumps(
            {**{key: read(key) for key in clock.FILES}, "matched": paired()},
            indent=2,
            allow_nan=False,
        )
    )
