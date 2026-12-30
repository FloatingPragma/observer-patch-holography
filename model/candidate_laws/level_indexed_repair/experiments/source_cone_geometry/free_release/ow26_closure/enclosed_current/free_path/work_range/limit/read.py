"""Certify the frozen first payees' limiting range changes using only integers."""

from collections import Counter, deque
from fractions import Fraction
from functools import lru_cache
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SELECT = run_path(str(HERE.parent / "selection.py"))
load = SELECT["load"]


def certify(panel, scale):
    names, near, barrier = (panel[k] for k in ("names", "near", "barrier"))
    n = len(names)
    ix = {u: i for i, u in enumerate(names)}
    assert (
        names == sorted(set(names)) and min(names) >= 0 and max(names) < panel["sink"]
    )
    assert n == len(near) == len(barrier) and scale > 0 and min(barrier) > 0
    assert all(len(row) == 3 and all(0 <= j <= n for j in row) for row in near)
    assert all(
        near[j].count(i) == row.count(j)
        for i, row in enumerate(near)
        for j in row
        if j != n
    )
    ground = {i for i, row in enumerate(near) if n in row}
    todo = deque(ground)
    while todo:
        for v in near[todo.popleft()]:
            if v < n and v not in ground:
                ground.add(v)
                todo.append(v)
    assert len(ground) == n

    def lap(z):
        w = [*z, 0]
        return [3 * w[i] - sum(w[j] for j in row) for i, row in enumerate(near)]

    assert min(lap(barrier)) >= 1
    columns, residual = {}, {}
    for u, proposal in panel["columns"].items():
        u = int(u)
        assert u in ix and len(proposal) == n
        diff = lap(proposal)
        diff[ix[u]] -= scale
        columns[u] = proposal
        residual[u] = max(map(abs, diff))

    def dipole_at(a, b, donor):
        i = ix[donor]
        mid = columns[a][i] - columns[b][i]
        error = (residual[a] + residual[b]) * barrier[i] if a != b else 0
        return mid - error, mid + error

    @lru_cache(maxsize=None)
    def finite_bound(a, b):
        if a == b:
            return 0
        z = [x - y for x, y in zip(columns[a], columns[b], strict=True)]
        error = residual[a] + residual[b]
        lo = [x - error * t for x, t in zip(z, barrier, strict=True)] + [0]
        hi = [x + error * t for x, t in zip(z, barrier, strict=True)] + [0]
        vacancies = max(sum(max(0, y) for y in hi), sum(max(0, -y) for y in lo))
        remainder = 0
        for row in near:
            worst = 0
            for j in range(3):
                c, d, e = row[j], row[(j + 1) % 3], row[(j + 2) % 3]
                worst = max(worst, 2 * hi[c] - lo[d] - lo[e], hi[d] + hi[e] - 2 * lo[c])
            remainder += worst
        return 3 * vacancies + remainder

    def effect(s, b, h):
        if b == h:
            return Fraction(0), Fraction(0), 1
        # The independent purchase columns are h, b, s, respectively.
        terms = [(h, s, h), (s, b, b), (b, h, s)]
        boxes = [dipole_at(*row) for row in terms]
        lo, hi = (sum(x[j] for x in boxes) for j in (0, 1))
        if lo <= 0 <= hi:
            return Fraction(lo, scale), Fraction(hi, scale), None
        # finite_bound is symmetric under reversing the dipole.
        err = sum(finite_bound(*sorted((a, z))) for a, z, _ in terms)
        gap = min(abs(lo), abs(hi))
        threshold = err // (3 * gap) + 1
        assert 3 * threshold * gap > err
        return Fraction(lo, scale), Fraction(hi, scale), threshold

    doors = {
        u: [names[j] if j < n else panel["sink"] for j in near[i]]
        for u, i in ix.items()
    }
    return doors, effect


def compare(data):
    selected = SELECT["selections"]()
    finite, purchased = run_path(str(HERE.parent / "read.py"))["report"]()
    assert purchased == 1656
    survey = load(HERE.parent / "bids.json.gz")
    raw = load(HERE.parents[1] / "held.json.gz")
    train = load(HERE.parents[1] / "training.json.gz")
    contacts = load(HERE.parents[1] / "contacts.json.gz")
    assert set(data["levels"]) == {"2", "3", "202"}
    totals = Counter()
    largest = 0
    changed = Counter()
    pair = {}
    for level, panel in data["levels"].items():
        doors, effect = certify(panel, data["scale"])
        for key, rows in selected.items():
            if key.split("/")[0] != level:
                continue
            roster = {int(u): v for u, v in train[key]["roster"].items()}
            assert survey[key]["sink"] == panel["sink"]
            assert all(
                doors[int(u)] == row[0] for u, row in survey[key]["roster"].items()
            )
            assert all(doors[int(u)] == row for u, row in contacts[key].items())
            assert all(doors[u] == row[0] for u, row in roster.items())
            counts = Counter()
            for label, (s, _, launcher, blank, new, *_) in rows.items():
                actual = SELECT["route"](
                    launcher, raw[key][label], roster, panel["sink"]
                )[0]
                assert actual[1] == new
                lo, hi, threshold = effect(s, blank, new)
                result = (
                    "equal"
                    if blank == new
                    else "closer"
                    if hi < 0
                    else "farther"
                    if lo > 0
                    else "unresolved"
                )
                counts[result] += 1
                for k in (24, 96):
                    for arm in ("blank", "treated"):
                        p = finite[key, label, k][arm]
                        finite_sign = (p[2] > p[1]) - (p[2] < p[1])
                        if result != "unresolved":
                            limit_sign = int(lo > 0) - int(hi < 0)
                            changed[k, arm] += int(limit_sign != finite_sign)
                if threshold is not None:
                    largest = max(largest, threshold)
                if key == "202/1477" and label in ("0/96/1", "0/96/2"):
                    pair[label] = (blank, new, lo, hi, threshold)
            totals.update(counts)
            print(key, dict(sorted(counts.items())))
    for label, (blank, new, lo, hi, threshold) in sorted(pair.items()):
        print(
            f"202/1477 {label}: {blank} vs {new}, certified squared change [{lo}, {hi}], N ≥ {threshold}."
        )
    print("All first payees:", dict(totals), "Uniform sufficient N:", largest)
    print(
        "Changed first-payee classifications relative to finite rulers:", dict(changed)
    )
    assert totals == {"closer": 80, "equal": 62, "farther": 50}
    assert changed == {
        (24, "blank"): 24,
        (24, "treated"): 23,
        (96, "blank"): 2,
        (96, "treated"): 7,
    }
    assert largest <= 36292
    for name, expected, limits, dose in (
        ("0/96/1", (4, 6), ("-0.161128065", "-0.161128062"), 1253),
        ("0/96/2", (9, 1), ("0.163520920", "0.163520923"), 1143),
    ):
        b, h, lo, hi, threshold = pair[name]
        assert (b, h) == expected and threshold <= dose
        assert Fraction(limits[0]) < lo <= hi < Fraction(limits[1])
    return totals, pair, largest


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    compare(load(HERE / "witness.json.gz"))
