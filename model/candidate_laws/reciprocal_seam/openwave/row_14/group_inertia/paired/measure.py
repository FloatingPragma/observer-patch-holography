"""Exchange the same nine on both alternatives. Only the opening differs."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import asin
from pathlib import Path
import sys

import numpy as np

from .. import study as base
from ....check_readings import check

HERE = Path(__file__).resolve().parent
rnd = base.rnd
src = base.prev.src


def overlap(f, n, c, writes, stationary):
    """Undo both electric words after n records. Return <N|P> after unlabelling."""
    final = []
    R = f.phase**n
    for a, W in zip(writes, stationary, strict=True):
        y = R * (c + a)
        # The two Weyl phases come from the forward and inverse bookings.
        phi = np.imag(np.vdot(c, a) - np.vdot(y, a)) - n * float(W) / 6
        final.append((y - a, phi))
    (v, left), (w, right) = final
    return np.exp(
        -0.5 * np.linalg.norm(v - w) ** 2 + 1j * (right - left + np.vdot(v, w).imag)
    )


def blank(z):
    # Recombine after masking P, retaining both collar outcomes in the adjoint.
    terms = src.repair_terms(6, 0)
    a, b = (sum(float(t.amplitude) ** 2 for t in terms if t.left == k) for k in (5, 4))
    assert a == b == 0.5
    return [rnd(a * a + b * b + 2 * a * b * (mask * z).real) for mask in (1, -1j)]


def run(mounted=False):
    raw = (base.HERE / "result.json").read_bytes()
    prior = json.loads(raw)
    other = (HERE.parents[2] / "row_13/passive_groups/result.json").read_bytes()
    t, m, D, f, digest = base.chart(mounted)
    header = {
        k: prior[k] for k in ("release", "manifest_sha256", "archive_sha256", "seed")
    }
    assert (
        digest == header["archive_sha256"]
        and header["manifest_sha256"] == base.prev.old.source.PINS[0]
    )
    assert all(json.loads(other)[k] == v for k, v in header.items())
    q = np.zeros(len(D), object)
    q[[32, 17]] = -3
    q[list(src.TIPS)] = 1
    E = D.T @ (m.exact @ q)
    reports, _, _ = src.services(t, D, E, m)
    contact = t.seams.index((14, 17))
    bridge = t.seams.index((17, 19))
    e = F(int(E[contact]), m.den)
    delta = F(1, 2) - e / 3
    assert str(delta) == prior["gap"]
    assert np.linalg.norm(f.write[:, bridge]) < 1e-12
    assert all(
        x[1][bridge] == (3 * m.den if name.endswith("U") else 0)
        for name, x in reports.items()
    )
    for a, b in ((4, 5), (5, 4)):
        w = src.swap_term(a, b)
        assert w.amplitude == 1 and (w.left, w.right) == (b, a)
        assert w.flux == (-3 if a == 4 else 3)
    h = 3 * f.write[:, contact]
    mean = np.vdot(h, h).real
    v = np.exp(-0.5 * np.linalg.norm((f.phase - 1) * h) ** 2)
    idle = np.exp(-1j / 12)
    paired = v * np.exp(1j * float(delta) / 6)
    k = np.flatnonzero(f.c[contact])[0]
    cycle = f.c[:, k] * f.c[contact, k]
    assert cycle[contact] == 1 and not (D @ cycle).any()
    bias = f.write @ cycle
    changed = paired * np.exp(-1j / 18)
    trials = 0
    for case in prior["cases"][:4]:
        seq = case["moves"]
        assert all(sorted(pair) != [17, 19] for pair in seq)
        for block in case["blocks"]:
            trade = block["traded"]
            J = base.verify_moves(t, case["to"], trade, seq)
            for first in "LU":
                labels = [first + x for x in "LU"]
                qN, initial = reports[labels[0]]
                active = initial.copy()
                if trade:
                    active[t.seams.index(base.prev.ACTIVE)] += (qN[70] - qN[29]) * m.den
                assert active[contact] == E[contact]
                c = f.write @ np.asarray(active / m.den, float)
                assert np.array_equal(
                    J[labels[1]] - J[labels[0]], 3 * (np.arange(len(active)) == contact)
                )
                writes = [f.write @ J[k] for k in labels]
                q0 = (D @ active) // m.den
                stationary = [
                    base.cost(m, q0 + D @ J[k] + i * 3 * D[:, bridge])
                    for i, k in enumerate(labels)
                ]
                prices = [base.cost(m, q0 + i * 3 * D[:, bridge]) for i in (0, 1)]
                assert prices[1] - prices[0] == F(1, 2)
                assert abs(overlap(f, 1, c, [0 * c, 0 * c], prices) - idle) < 1e-11
                assert abs(overlap(f, 0, c, writes, stationary) - 1) < 1e-11
                assert (
                    abs(overlap(f, 1, c + bias, writes, stationary) - idle * changed)
                    < 1e-11
                )
                z = overlap(f, 1, c, writes, stationary)
                assert abs(z - idle * paired) < 1e-11
                trials += 1
    assert trials == 16
    err = 0.00004
    wrong = paired * idle**2
    return dict(
        **header,
        prior_sha256=sha256(raw).hexdigest(),
        groups_sha256=sha256(other).hexdigest(),
        comparisons=trials,
        contact=[14, 17],
        electric=str(e),
        gap=str(delta),
        relative_quanta=rnd(mean),
        visibility=rnd(v),
        all_waits_floor=rnd(np.exp(-2 * mean)),
        single=dict(idle=blank(idle), driven=blank(paired * idle), marked=blank(0j)),
        paired=dict(
            positive_signs=blank(paired),
            opposite_work=["1/2", "-1/2"],
            guarded_same=blank(1 + 0j),
            unguarded_same=blank(wrong),
            false_gap=rnd(6 * np.angle(wrong)),
        ),
        missed_pulse=dict(
            face=int(k), driven=blank(idle * changed), gap=rnd(6 * np.angle(changed))
        ),
        tolerance=dict(
            complex=err,
            paired=rnd(6 * asin(err / v)),
            single=rnd(6 * (asin(err / v) + asin(err))),
        ),
    )


if __name__ == "__main__":
    result = run("--mounted" in sys.argv)
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(json.dumps(result, indent=2) + "\n")
    check(result, json.loads(path.read_bytes()), {}, floats=1e-9)
    print(result)
