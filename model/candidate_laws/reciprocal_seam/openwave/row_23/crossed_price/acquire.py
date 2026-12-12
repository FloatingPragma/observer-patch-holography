"""Independent dressed visits on the unstaged Level 4 contact."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....electric import repair_terms, swap_term, CHARGE_THIRDS as Q
from ..two_cut import acquire as sphere

HERE = Path(__file__).parent
UNIT = 10**12
BRIDGE = (3665, 3676)
ROUTE = (3670, 3676, 3665, 3667)
DITHERS = [(0, 0), (1, 1), (1, -1), (-1, 1), (-1, -1)]
CASES = {
    "original": (128, 18),
    "shift": (128, 18),
    "delay": (128, 18),
    "shorter": (96, 18),
    "changed": (128, 27),
    "mark_start": (128, 18),
    "mark_gap": (128, 18),
    "no_middle": (128, 18),
    "no_echo": (128, 18),
}
SAMPLE = [0, 1, 9, 10, 14, 15, 20, 28, 30, 40]


def inspect(mounted):
    assert sphere.digest(sphere.CHART) == sphere.DIGEST
    if mounted:
        path = sphere.ROOT / "level4/manifest.json"
        assert sphere.digest(path) == sphere.MANIFEST
        assert (
            json.loads(path.read_bytes())["files"]["level4/" + sphere.NAME]["sha256"]
            == sphere.DIGEST
        )
    g, bridges, _ = sphere.graph(4)
    with np.load(sphere.CHART) as data:
        n, r, p, rev = (
            data[key] for key in ("neighbors", "primary_rows", "mouths", "reverse")
        )
        candidates = []
        for a, b in bridges.edges:
            if r[a, 2] != 2 or r[b, 2] != 2 or n[a, r[a, 3]] != b or n[b, r[b, 3]] != a:
                continue
            assert sorted([r[a, 0], r[b, 0]]) == [0, 2]
            candidates.append([int(a), int(b), g.degree(a), g.degree(b)])
        assert [row[:2] for row in candidates if min(row[2:]) > 1] == [list(BRIDGE)]
        assert [r[i, 0] for i in BRIDGE] == [2, 0]
        rows = []
        for a, b in list(zip(ROUTE, ROUTE[1:])) + [(3667, 3664), (3667, 3666)]:
            assert g.has_edge(a, b)
            i = int(np.flatnonzero(n[a] == b)[0])
            j = int(rev[a, i])
            assert n[b, j] == a and rev[b, j] == i

            def rank(x, k):
                return int(r[x, 8 + 2 * k]) + 256 * int(r[x, 9 + 2 * k])

            assert rank(a, i) == rank(b, j) > 0
            rows.append([a, i, int(p[a, i]), b, j, int(p[b, j]), rank(a, i)])
        assert rows[1][-1] == 22
    return sorted(candidates), rows


def hardware():
    stock = {3665: 6, 3676: 0, 3670: 1, 3667: 0, 3664: 2, 3666: 3}
    fields = {
        (3670, 3676): 1,
        BRIDGE: -1,
        (3665, 3667): -2,
        (3667, 3664): -1,
        (3667, 3666): -1,
    }

    def gauss():
        for x, q in stock.items():
            assert (
                sum(e * ((i == x) - (j == x)) for (i, j), e in fields.items()) == Q[q]
            )

    def move():
        steps = list(zip(ROUTE, ROUTE[1:]))
        for a, b in steps + steps[-2::-1]:
            i, j = (a, b) if (a, b) in fields else (b, a)
            z = swap_term(stock[i], stock[j], fields[i, j])
            stock[i], stock[j] = z.left, z.right
            fields[i, j] = z.flux
            gauss()

    gauss()
    terms = repair_terms(6, 0, -1)
    assert len(terms) == 4
    amps = np.array([0.0] + [float(z.amplitude) for z in terms])
    blank = np.eye(5)[0]
    J = np.eye(5) - np.outer(amps - blank, amps - blank)
    np.testing.assert_allclose(J @ blank, amps)
    np.testing.assert_allclose(J @ J, np.eye(5))
    table = []
    for z in [None, *terms]:
        if z:
            stock[3665], stock[3676] = z.left, z.right
            fields[BRIDGE] = z.flux
            gauss()
        start = stock.copy(), fields.copy()
        before = fields[BRIDGE]
        move()
        assert (stock[3670], stock[3667]) == (0, 1)
        assert all(stock[x] == start[0][x] for x in BRIDGE)
        during = fields[BRIDGE]
        assert fields[(3670, 3676)] == 0 and fields[(3665, 3667)] == -3
        move()
        assert (stock, fields) == start
        table.append(
            [
                stock[3665],
                stock[3676],
                None if z is None else int(z.collar[0]),
                before,
                during,
                during**2 - before**2,
            ]
        )
    return table, amps, J


def measure(direct=False):
    table, amp, J = hardware()
    n = np.array([int(x[1] == 5) for x in table])
    bins = np.array([0] + [1 if x[1] == 5 else 2 for x in table[1:]])
    rho = np.outer(amp, amp)
    mark = n[:, None] == n

    def counts(rho, weight=1):
        # Blank, negative at 3676, negative at 3665. Sum both private coins.
        p = rho.diagonal().real
        assert p.min() > -1e-10 and abs(p.sum() - weight) < 1e-10
        return (
            np.rint(UNIT * np.bincount(bins, weights=p, minlength=3))
            .astype(int)
            .tolist()
        )

    history = []
    for i in (0, 1):
        for j in (0, 1):
            a = amp * (n == i)
            b = (J @ a) * (n == j)
            c = J @ b
            history.append([i, j, *counts(np.outer(c, c), b @ b)])
    fields = np.array([x[3:5] for x in table])

    def turn(state, phase):
        return phase[:, None] * state * phase.conjugate()

    def visit(state, k, t, d, late=False):
        assert 0 <= d <= t
        # Common exterior cancels. Multiply the two measured diagonal factors.
        phases = np.exp(-1j * fields**2 / (6 * k))
        phase = np.ones(5, dtype=complex)
        for i in range(t):
            phase *= phases[:, int(i >= t - d if late else i < d)]
        return turn(state, phase)

    def echo(state, q):
        return J @ turn(state, (-1j) ** (q * n)) @ J.T

    calibrations = {}
    for k in (18, 27):
        calibrations[str(k)] = [
            [t, d, *[counts(echo(visit(rho, k, t, d), q)) for q in (0, 1)]]
            for t, d in [(0, 0), (1, 0), (1, 1)]
        ]

    def trial(name, u, q, x, y, keep=False, reverse=False):
        T, k = CASES[name]
        s = rho * mark if name == "mark_start" else rho
        for i, d in enumerate([T // 2 + u + x, T // 2 - u + y]):
            s = visit(s, k, T, d, name == "shift")
            if i == 0 and (
                name == "mark_gap" or keep
            ):  # mark after J, before second visit
                s = echo(s, q) * mark
            elif name != "no_echo" and (i or name != "no_middle"):
                s = echo(s, q + 2 * int(reverse and i == 1))
        if name == "delay":
            s = visit(s, k, 17, 0)
        return counts(s)

    if direct:
        # New zero-dither bank. Each phase receives equal weight.
        return dict(
            plan=sha256((HERE / "PRICE_PLAN.md").read_bytes()).hexdigest(),
            first_bank=sha256((HERE / "records.json").read_bytes()).hexdigest(),
            unit=UNIT,
            conditions=["unmarked", "marked", "reversed"],
            banks=[
                dict(
                    mode=name,
                    window=t,
                    kappa=k,
                    data=[
                        [
                            u,
                            *[
                                [
                                    trial(name, u, q, 0, 0, keep, reverse)
                                    for q in range(4)
                                ]
                                for keep, reverse in (
                                    (False, False),
                                    (True, False),
                                    (False, True),
                                )
                            ],
                        ]
                        for u in (
                            range(61) if name in ("original", "changed") else SAMPLE
                        )
                    ],
                )
                for name, (t, k) in CASES.items()
                if name in ("original", "changed", "delay", "shift", "shorter")
            ],
        )
    banks = []
    for name, (t, k) in CASES.items():
        us = range(61) if name in ("original", "changed") else SAMPLE
        banks.append(
            dict(
                mode=name,
                window=t,
                kappa=k,
                data=[
                    [
                        u,
                        *[
                            [trial(name, u, q, x, y) for x, y in DITHERS]
                            for q in (0, 1)
                        ],
                    ]
                    for u in us
                ],
            )
        )
    return dict(
        ledger=table,
        opening=counts(rho),
        history=history,
        clock=calibrations,
        unit=UNIT,
        dithers=DITHERS,
        banks=banks,
    )


def acquire(mounted, direct=False):
    candidates, route = inspect(mounted)
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=sphere.MANIFEST,
        sphere=sphere.DIGEST,
        design=sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        strict_bridges=candidates,
        route=route,
        **measure(direct),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = ArgumentParser()
    p.add_argument("--archive-only", action="store_true")
    p.add_argument("--write", action="store_true")
    p.add_argument("--direct", action="store_true")
    opt = p.parse_args()
    out = acquire(not opt.archive_only, opt.direct)
    f = HERE / ("direct.json" if opt.direct else "records.json")
    if opt.write:
        with f.open("x") as handle:
            json.dump(out, handle, separators=(",", ":"))
            handle.write("\n")
    saved = json.loads(f.read_bytes())
    for a, b in zip(out["banks"], saved["banks"], strict=True):
        for s, t in zip(a.pop("data"), b.pop("data"), strict=True):
            assert s[0] == t[0]
            np.testing.assert_allclose(s[1:], t[1:], atol=1, rtol=0)
    assert json.loads(json.dumps(out)) == saved
    print("Verified charged visits, source histories, both clocks and all price bins.")
