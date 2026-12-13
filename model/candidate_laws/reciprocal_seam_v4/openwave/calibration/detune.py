"""Compare the positive sweep reading on charged sectors of a Level 1 guide."""

import numpy as np

from ...dynamics import RATE, Sector
from ...research.free_records.box import cli
from ...research.observer_clock.action import source
from . import screen


def expectation(v, op):
    return float(np.vdot(v, op @ v).real)


def single():
    """Only 5 and 21 released, lower at 5, detuned by the second link."""
    s = Sector(((5, 21),), {5: 5, 21: 1}, (-1,))
    q = 2 * (np.eye(2) - np.eye(2)[s.swaps[0]])
    cost = np.diag(s.electric)
    corrected = q + (2 / RATE) * cost
    u = np.column_stack([s.evolve(1, e) for e in np.eye(2)])
    np.testing.assert_allclose(
        u.conj().T @ corrected @ u, corrected, atol=1e-13, rtol=0
    )
    return [
        dict(
            count=t,
            q=expectation(v, q),
            field=expectation(v, cost),
            corrected=expectation(v, corrected),
        )
        for t, v in enumerate([s.launch(), s.evolve(1)])
    ]


def pendant():
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    e = source.potential_field(chart, {0: -3, 16: 1, 12: 1, 3: 1})
    edges = ((12, 16), (16, 0))
    s = Sector(
        edges,
        {0: 5, 16: 1, 12: 1},
        tuple(int(chart.reading(e, *edge)) for edge in edges),
    )
    assert s.fluxes == ((1, 2), (1, -2), (-3, -2))
    reports = []
    for n in (0, 2):
        v, w = s.evolve(n), s.evolve(n + 1)
        p = [
            float((abs(u - u[s.swaps[j]]) ** 2).sum() / 4)
            for u, j in ((v, 0), (v, 1), (w, 1))
        ]
        reports.append(
            dict(
                count=n,
                lower_0_16_12=(abs(v) ** 2).tolist(),
                field=float(abs(v) ** 2 @ s.electric),
                odd_a_b_after_a=p,
                q=3 * p[0] + 2 * p[1] + 2 * p[2],
            )
        )
    return reports


def guide(shift):
    s = Sector(((2, 5), (5, 21)), {2: 5, 5: 1, 21: 1}, (-2, -2 + shift))
    assert s.layers == ((0,), (1,))
    assert s.exterior == (-1, 1 - shift, -1 + shift)
    np.testing.assert_array_equal(s.fluxes, screen.Z + [0, shift])
    unit = np.eye(3)
    a, b = [unit - unit[p] for p in s.swaps]
    first, sweep = [np.column_stack([s.evolve(t, e) for e in unit]) for t in (1, 2)]
    undetuned = (unit + 1j * unit[s.swaps[0]]) / (1 + 1j)

    def record(v):
        p = [(abs(v - v[perm]) ** 2).sum() / 4 for perm in s.swaps]
        result = dict(
            lower=(abs(v) ** 2).tolist(), odd_a=float(p[0]), odd_b=float(p[1])
        )
        for name, gate in (("registered", first), ("undetuned", undetuned)):
            w = gate @ v
            odd = float(abs(w[1] - w[2]) ** 2 / 2)
            result[name] = dict(odd_after_a=odd, q=float(3 * p[0] + 2 * p[1] + 2 * odd))
        return result

    x, y, z = unit
    r = (x - 1j * y) / np.sqrt(2)
    trials = {}
    for key, v in [
        ("sharp", x),
        ("plus", (r + z) / np.sqrt(2)),
        ("minus", (r - z) / np.sqrt(2)),
    ]:
        trials[key] = dict(
            start=record(v), half=(abs(first @ v) ** 2).tolist(), end=record(sweep @ v)
        )
    for stage in ("start", "half", "end"):
        p, m = [trials[k][stage] for k in ("plus", "minus")]
        if stage != "half":
            p, m = p["lower"], m["lower"]
        np.testing.assert_allclose(p, m, atol=1e-13, rtol=0)

    operators = {}
    for name, gate in (("registered", first), ("undetuned", undetuned)):
        q = 1.5 * a + b + gate.conj().T @ b @ gate
        delta = sweep.conj().T @ q @ sweep - q
        if not shift:
            np.testing.assert_allclose(delta, 0, atol=1e-13, rtol=0)
        contrast = 2 * float(np.vdot(r, delta @ z).real)
        drift = [
            trials[k]["end"][name]["q"] - trials[k]["start"][name]["q"]
            for k in ("plus", "minus")
        ]
        np.testing.assert_allclose(contrast, drift[0] - drift[1], rtol=0, atol=1e-13)
        operators[name] = dict(
            norm=float(np.linalg.norm(delta, ord=2)), contrast=contrast
        )
    return dict(
        fields=[list(f) for f in s.fluxes],
        exterior=list(s.exterior),
        trials=trials,
        operators=operators,
    )


def read(mounted=False):
    info = screen.ports(mounted)
    return dict(
        release=info["release"],
        manifest_sha256=info["manifest_sha256"],
        owners=list(screen.IDS),
        exterior_ports=list(screen.PORTS),
        priorities=[10, 11],
        single=single(),
        pendant_12_16_0=pendant(),
        detuned=guide(1),
        control=guide(0),
    )


if __name__ == "__main__":
    cli(read, __file__)
