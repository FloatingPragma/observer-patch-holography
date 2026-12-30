"""Check held first-shell hits, mutual price intervals and available finite purchases."""

from array import array
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
import gzip
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "routes.py"))
OLD = run_path(str(HERE.parent / "read.py"))
SCALE = 2**32


def certify(data, rows, raw):
    cursor = 0
    rulers = {}
    old_scale = data["scale"]
    assert old_scale % SCALE == 0
    for level in sorted(data["levels"]):
        p = data["levels"][level]
        names = p["names"]
        n = len(names)
        indices = {v: i for i, v in enumerate(names)}
        near, bar = p["near"], p["barrier"]
        # Interchanging the two lanes is an exact graph automorphism, including all drains.
        sides = {
            u: [names[j] if j < n else p["sink"] for j in r]
            for u, r in zip(names, near, strict=True)
        }
        assert all(
            sorted(v ^ 1 if v != p["sink"] else v for v in door) == sorted(sides[u ^ 1])
            for u, door in sides.items()
        )
        cols = {}
        errors = {}

        def lap(z):
            ext = [*z, 0]
            return [3 * ext[i] - sum(ext[j] for j in row) for i, row in enumerate(near)]

        assert min(lap(bar)) >= 1 and min(bar) > 0
        for u in R["needed"](rows, level):
            if str(u) in p["columns"]:
                z = p["columns"][str(u)]
                scale = old_scale
            else:
                col = array("q")
                assert col.itemsize == 8
                col.frombytes(raw[cursor : cursor + 8 * n])
                cursor += 8 * n
                if sys.byteorder != "little":
                    col.byteswap()
                assert len(col) == n
                z = col.tolist()
                scale = SCALE
            residual = lap(z)
            residual[indices[u]] -= scale
            mul = old_scale // scale
            cols[u] = [v * mul for v in z]
            errors[u] = max(map(abs, residual)) * mul
        rulers[level] = make_ruler(cols, errors, indices, bar, old_scale)
    assert cursor == len(raw)
    return rulers


def make_ruler(cols, errors, idx, bar, scale):
    @lru_cache(maxsize=None)
    def bounds(a, b):
        if a == b:
            return Q(0), Q(0)
        i, j = idx[a], idx[b]
        mid = cols[a][i] + cols[b][j] - cols[a][j] - cols[b][i]
        eps = (errors[a] + errors[b]) * (bar[i] + bar[j])
        assert mid > eps
        return Q(mid - eps, scale), Q(mid + eps, scale)

    return bounds


def effect(points, price):
    if None in points:
        return None
    b, h = points
    if (
        sorted(b) == sorted(h)
        or sorted(x ^ 1 for x in b) == sorted(h)
        or (b[0] == b[1] and h[0] == h[1])
    ):
        return Q(0), Q(0)
    x, y = price(*b), price(*h)
    return y[0] - x[1], y[1] - x[0]


def classify(delta):
    if delta is None:
        return "missing"
    lo, hi = delta
    if lo > 0:
        return "wider"
    if hi < 0:
        return "narrower"
    return "equal" if lo == hi == 0 else "unresolved"


def finite_prices(data=None):
    bids = R["load"](HERE.parent / "bids.json.gz")
    extra = R["load"](HERE / "purchases.json.gz")
    for key, row in extra.items():
        old = bids[key]
        if data is not None:
            full, _ = R["doors_and_depth"](data["levels"][key.split("/")[0]])
            assert all(full[int(u)] == cell[0] for u, cell in row["roster"].items())
        assert old["sink"] == row["sink"]
        for u, v in row["roster"].items():
            assert u not in old["roster"] or old["roster"][u] == v
            old["roster"][u] = v
        for arm, columns in row["ruler"].items():
            assert not (columns.keys() & old["ruler"][arm].keys())
            old["ruler"][arm].update(columns)
    cache = {}

    def look(key, arm, k, pair):
        a, b = pair
        if a == b:
            return Q(0)
        needed = ((key, arm, k, a), (key, arm, k, b))
        for tag in needed:
            _, _, _, u = tag
            if tag in cache:
                continue
            shops = bids[key]["ruler"][arm]
            name = f"{u}/{k}"
            if name not in shops:
                return None
            cache[tag] = OLD["debit_totals"](bids[key], shops[name], u, k)
        f, g = map(cache.get, needed)
        val = Q(f[a] + g[b] - f[b] - g[a], 3 * k)
        assert val > 0
        return val

    return look


def analyze(data, rows, raw, report):
    rulers = certify(data, rows, raw)
    tab = defaultdict(Counter)
    results = {}
    finite = finite_prices(data)
    for key, r in rows.items():
        k, s, q, p, v = key
        level = k.split("/")[0]
        d = r["stages"]
        assert d["launch"] == [(p, v)] * 2
        results[key] = {}
        for stage, points in d.items():
            if stage == "launch":
                continue
            delta = effect(points, rulers[level])
            sign = classify(delta)
            results[key][stage] = delta
            groups = ["all"]
            if r["near"]:
                groups.extend(("near", f"L{level}"))
                if r["launch_fixed"]:
                    groups.extend(("fixed", f"L{level} fixed"))
                if r["launch_fixed"] and r["through_live"]:
                    groups.append("through control")
            for group in groups:
                tab[group, stage][sign] += 1
            if sign not in ("missing", "unresolved"):
                all_checks = []
                for arm in ("blank", f"{s}/{q}"):
                    for amount in (24, 96):
                        b, h = [finite(k, arm, amount, z) for z in points]
                        if b is None or h is None:
                            continue
                        lab = classify((h - b, h - b))
                        all_checks.append(lab == sign)
                if len(all_checks) == 4:
                    for group in groups:
                        tab[group, stage]["finite4"] += 1
                        tab[group, stage]["agree4"] += int(all(all_checks))
    if report:
        for group in ("all", "near", "fixed", "through control", "L202", "L202 fixed"):
            for stage in ("first", "through", "shell", "last"):
                print(group, stage, dict(tab[group, stage]))
        for key in sorted(rows):
            r = rows[key]
            if r["near"] and r["launch_fixed"]:
                print(
                    "fixed",
                    key,
                    r["stages"]["first"][0],
                    [
                        (
                            name,
                            r["stages"][name],
                            tuple(float(z) for z in results[key][name])
                            if results[key][name]
                            else None,
                        )
                        for name in ("through", "shell", "last")
                    ],
                )
    for group, expected in (
        ("all", (88, 75, 122, 3)),
        ("near", (17, 53, 26, 0)),
        ("fixed", (1, 8, 4, 0)),
        ("L202", (11, 10, 11, 0)),
    ):
        assert (
            tuple(
                tab[group, "shell"][x]
                for x in ("narrower", "equal", "wider", "missing")
            )
            == expected
        )
    assert (
        tab["through control", "through"]["wider"] == 5
        and tab["through control", "through"]["narrower"] == 2
    )
    assert not any(z["unresolved"] for z in tab.values())
    for stage in ("through", "shell"):
        assert tab["fixed", stage]["finite4"] == tab["fixed", stage]["agree4"] == 13
    # Check displacement of both members and the available terminal controls.
    both_moved = Counter()
    before_catch = 0
    for key, row in rows.items():
        ends = row["stages"]["last"]
        if None not in ends:
            assert sorted(ends[0]) != sorted(ends[1])
        if not (row["near"] and row["launch_fixed"]):
            continue
        for stage in ("through", "shell"):
            old, new = row["stages"][stage]
            if all(a != b for a, b in zip(old, new, strict=True)):
                both_moved[stage, classify(results[key][stage])] += 1
        if row["through_live"] and all(x[0] == x[1] for x in ends):
            before_catch += int(classify(results[key]["through"]) != "equal")
    assert both_moved["shell", "wider"] == 4 and both_moved["shell", "narrower"] == 1
    assert (
        both_moved["through", "wider"] == 1 and both_moved["through", "narrower"] == 0
    )
    assert before_catch == 4
    controls = {}
    for key, r in rows.items():
        if not (r["near"] and r["launch_fixed"]):
            continue
        k, s, _, p, v = key
        h, j = r["stages"]["first"][0]
        D = rulers[k.split("/")[0]]
        # Polarization bounds the angle of the two launch chords on this same ruler.
        hi = D(h, v)[1] + D(p, j)[1] - D(h, j)[0] - D(p, v)[0]
        assert max(0, hi) ** 2 < 4 * Q(174, 1000) ** 2 * D(p, h)[0] * D(v, j)[0]
        if key == ("202/2026", 7, 96, 1, 2):
            for a, b, bracket in (
                (p, h, ("1.1052", "1.1054")),
                (v, j, ("1.0114", "1.0117")),
            ):
                x, y, z = D(s, a), D(a, b), D(s, b)
                nu = x[1] + y[1] - z[0]
                nl = x[0] + y[0] - z[1]
                lo = x[0] - max(0, nu) ** 2 / (4 * y[0])
                hi = x[1] - max(0, nl) ** 2 / (4 * y[1])
                assert Q(bracket[0]) ** 2 < lo <= hi < Q(bracket[1]) ** 2
        controls[key] = h == v and j == p
    assert sum(controls.values()) == 4
    return tab, results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = R["geometry"]()
    # Includes the complete grounded graph, reciprocal contacts and absorption audit.
    original = run_path(str(HERE.parent / "limit/read.py"))
    for panel in data["levels"].values():
        original["certify"](panel, data["scale"])
    rows = R["pairs"](data, held=True)
    analyze(data, rows, gzip.decompress((HERE / "columns.bin.gz").read_bytes()), True)
