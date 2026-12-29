"""Check the paid aperture and bound every integer lift with interval arithmetic."""

import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARTICLE = HERE.parents[5] / "experiments/particle_identification"
OPT = PARTICLE / "photon/charged_target/converted_pair"
OPEN = run_path(str(OPT / "opened_x_read.py"))
CHARGE = run_path(str(PARTICLE / "charge/read.py"))
X, D = OPEN["X"], OPEN["D"]


def aperture():
    """Recover the five sets of receivers from the three actual tickets at each payer."""
    rows = json.loads((HERE / "growth_turns.json").read_text())
    edges, distance, pending = {}, {X: 0}, {X}
    for level in range(5):
        new = set()
        for u in sorted(pending):
            pair = rows[str(u)]
            blank, turn = pair["blank"], pair["turn"]
            assert (
                blank["opening"] == blank["final"] == turn["opening"] == turn["final"]
            )
            stock, ready = OPEN["PRICED"](turn["opening"], (u,))[u]
            assert stock == 1 and blank["internal"] == {str(u): ""}
            issues = bytes.fromhex(turn["internal"][str(u)])
            assert list(issues) == [(ready + i) % 3 for i in range(3)]
            payees = tuple(sorted(map(int, turn["exits"])))
            assert len(payees) == 3 and blank["exits"] == {str(v): "" for v in payees}
            for v in payees:
                assert len(bytes.fromhex(turn["exits"][str(v)])) == 1
                assert bytes.fromhex(turn["exits"][str(v)])[0] == OPEN["SLOT"](u, v)
            assert set(payees) == set(OPEN["peers"](u))
            edges[u] = payees
            new.update(payees)
        pending = new - distance.keys()
        distance.update({v: level + 1 for v in pending})
    assert len(edges) == len(rows) == 31 and len(distance) == 46
    assert all(u in edges[v] for u, nbrs in edges.items() for v in nbrs if v in edges)
    assert all(u // 2 % 257 != 139 for u in distance)
    return edges, distance


def excluded(edges, residues, fixed, floor, ceiling=None):
    """Refute a proposed common interval using exact necessary bounds.

    A missing ceiling leaves gains unbounded above. Propagate each turn
    equation in both directions and round inward to the required residue.
    """
    low = {u: floor + (q - floor) % 3 for u, q in residues.items()}
    high = dict.fromkeys(residues)  # None means unbounded above

    def tighten(u, minimum=None, maximum=None):
        if minimum is not None:
            lower = minimum + (residues[u] - minimum) % 3
            low[u] = max(low[u], lower)
        if maximum is not None:
            upper = maximum - (maximum - residues[u]) % 3
            high[u] = upper if high[u] is None else min(high[u], upper)

    for u, value in fixed.items():
        tighten(u, value, value)
    if ceiling is not None:
        for u in residues:
            tighten(u, maximum=ceiling)
    while True:
        previous = low.copy(), high.copy()
        for u, nbrs in edges.items():
            floor_sum = sum(low[v] for v in nbrs)
            tighten(u, minimum=(floor_sum + 2) // 3)
            if all(high[v] is not None for v in nbrs):
                tighten(u, maximum=sum(high[v] for v in nbrs) // 3)
            for v in nbrs:
                others = [w for w in nbrs if w != v]
                if high[u] is not None:
                    tighten(v, maximum=3 * high[u] - sum(low[w] for w in others))
                if all(high[w] is not None for w in others):
                    tighten(v, minimum=3 * low[u] - sum(high[w] for w in others))
            if any(high[v] is not None and low[v] > high[v] for v in (u, *nbrs)):
                return True
        if previous == (low, high):
            return False


def verify():
    edges, distance = aperture()
    native = OPEN["load"](OPT / "opened_x.json.gz")
    gains = OPEN["calibrate"](native["settings"])
    OPEN["flights"](native["flights"], gains)
    q, _ = CHARGE["calibrate"](OPEN["load"](CHARGE["HERE"] / "books.json.gz"))
    left, right = OPEN["NX"]
    assert (left, right) == (32676876, 32676866)
    assert (q.get(left, 0), q.get(right, 0), q.get(X, 0), q[D]) == (0, 1, 0, 2)
    assert 3 * gains[X] - gains[D] == -8 and gains[left] == gains[right] == -4
    assert {u for u, h in gains.items() if h % 3 != q.get(u, 0)} == {left, right}
    profiles = ((5, 6, 12, 15, 21), (5, 9, 12, 15, 22))
    examples = json.loads((HERE / "growth_examples.json").read_text())
    for strict, bounds in enumerate(profiles):
        standards = set(gains) - {left, right} if strict else set(OPEN["CORE"])
        for radius, bound in enumerate(bounds, 1):
            sites = sorted(u for u in distance if distance[u] <= radius)
            equations = {u: vs for u, vs in edges.items() if distance[u] < radius}
            fixed = {u: int(gains[u]) for u in sites if u in standards}
            residues = {u: q.get(u, 0) for u in sites}
            assert all(fixed[u] == gains[u] for u in fixed)
            assert excluded(equations, residues, fixed, 1 - bound)

            def assignment(label):
                # These mathematical examples certify sharpness independently of
                # how they were found. Check each named station and paid turn.
                h = dict(zip(sites, examples[label], strict=True))
                assert all(type(x) is int for x in h.values())
                assert all(h[u] % 3 == residues[u] for u in sites)
                assert all(h[u] == value for u, value in fixed.items())
                assert all(
                    3 * h[u] == sum(h[v] for v in vs) for u, vs in equations.items()
                )
                if radius == 5:
                    # The aperture stops at M. Its two exterior columns can
                    # keep their original gains in every five-contact example.
                    assert set(OPEN["CORE"]) <= h.keys()
                    full = h | {u: int(gains[u]) for u in set(gains) - h.keys()}
                    assert all(hv % 3 == q.get(u, 0) for u, hv in full.items())
                    assert all(
                        3 * full[u] == sum(full[v] for v in OPEN["peers"](u))
                        for u in OPEN["CORE"]
                    )
                return h.values()

            assert min(assignment(f"{strict}/{radius}")) == -bound
            if radius == 5 and strict:
                assert excluded(equations, residues, fixed, -26, 26)
                assert max(map(abs, assignment("envelope"))) == 27
    return profiles


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, bounds in zip(
        ("eight worker gains", "previous individual outlet gains"), verify()
    ):
        print(name, "— at least one reading at or below", [-b for b in bounds])
    print(
        "With the individual outlet standards, the least possible peak absolute gain is 27."
    )
