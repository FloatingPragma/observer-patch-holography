"""A single receiver finishes before either contact can reopen."""

import argparse
import json
from math import ceil, log
from pathlib import Path

import numpy as np

from ..two_returns import measure as prior

HERE = Path(__file__).parent
FILE = HERE / "result.json"
BLOCK = 1020
TRIALS = 100_000
UNIT = prior.UNIT
pp = prior.pp
prob = prior.prev
SLOTS = prob.receiver.SLOTS
J = np.array([[0, 1], [-1, 0]])
JS = np.kron(J, np.eye(26))
BASIS = np.eye(54)
Q, P = BASIS[-2:]


def frame(mounted=False):
    src = prob.receiver.local.src
    old = json.loads(prior.FILE.read_bytes())
    t, c, area, _, _, archive = src.chart(1, mounted)
    assert old["manifest_sha256"] == src.PINS[0] and old["archive_sha256"] == archive
    assert old["prior_sha256"] == src.digest(prob.FILE)
    f = prob.receiver.local.Field(c.toarray(), area, t.seams, 1)
    r = t.seams.index(tuple(old["receiver"]))
    contacts = [t.seams.index(tuple(a)) for a in old["contacts"]]
    inv, _, _, amps = prob.detector(f, contacts, r)
    return old, f.phase, f.field[r], inv, amps


def gates(u, rotor, field, inv, blocks):
    """Each ordered block couples to one fixed meter quadrature."""
    for j in range(blocks):
        # q(u)=Re(u).q+Im(u).p, p(u)=q(i u).
        mode, z = (1j * u, -Q) if j % 3 == 1 else (u, P)
        local = mode * rotor ** (j * BLOCK)
        weights = np.r_[0, local.real, local.imag] @ inv / np.sqrt(2)
        A = field * rotor ** (j * BLOCK + SLOTS[:, None])
        E = np.sqrt(2) * np.column_stack([A.real, -A.imag])
        T = E * weights[:, None]
        phase = np.tril(T @ JS @ T.T, -1).sum()
        assert abs(weights.sum()) < 1e-10
        assert np.max(abs(T.sum(0) - np.r_[mode.real, mode.imag])) < 1e-10
        yield E, weights, z, phase


def swap(u, rotor, field, inv, rotation=None, correct=True):
    """Linear transformation including the signed shear of the meter."""
    T = BASIS.copy()
    norm, drift = [], []
    for j, (E, w, z, gamma) in enumerate(
        gates(u, rotor, field, inv, 3 if rotation is None else 6)
    ):
        direction = J @ z[-2:]
        if j == 3:
            c, s = -rotation.real, -rotation.imag
            T[-2:] = np.array([[c, -s], [s, c]]) @ T[-2:]
        norm.append(sum(abs(w)))
        drift.append(gamma)
        h = w @ E
        x, y = h @ T[:-2], z @ T
        T[:-2] += np.outer(JS @ h, y)
        T[-2:] += np.outer(direction, x if correct else x + gamma * y)
    return T, norm, drift


def phase_gate(x, y):
    gap = y - x
    length = np.linalg.norm(gap)
    u = gap / length
    lam = 1 + length / np.vdot(u, x)
    assert abs(abs(lam) - 1) < 1e-9
    return u, lam / abs(lam)


def binary(a, b, R, n, inv):
    """Report signed XX and YY with the stationary phase removed at source."""
    x, d = a * R**n, a * R ** (-SLOTS[-1])
    xi = d - x
    w = np.r_[0, xi.imag, -xi.real] @ inv
    assert abs(w.sum()) < 1e-10
    raw = []
    for y in (0, 1):
        h = y * b * R**n
        v = [
            prior.characteristic(h + x, j * xi / 2, -d, j * xi / 2, -h).real
            for j in (1, -1)
        ]
        raw.append([(v[0] + v[1]) / 2, (v[1] - v[0]) / 2])
    A, B = np.mean(raw, axis=0)
    assert np.max(abs(A - B - 1)) < 1e-9
    return pp([A[0], B[0]]), max(abs(A - B - 1))


def signed_loss(a, b, R, n):
    """One extra count in the incident free rotation only."""
    d = a * R**n
    other = b * R ** (n + 1)
    return (
        1
        - np.mean(
            [prior.characteristic(d * R + h, -d, -h).real for h in (other * 0, other)],
            axis=0,
        )
    ) / 2


def robust(loss, delta):
    # Triangle inequality on the direct sum of 26 number faults and two
    # address faults, restricted to the already number-correct component.
    weight = 26 * 27 + 2 * 108
    return 1 - 16 * (np.sqrt(loss) + delta * np.sqrt(weight)) ** 2


def budget(tests):
    # Exact inversion for the all-pass outcome, with a family-wise allowance.
    logratio = log(tests / 0.01)
    loss = -28 * np.expm1(-logratio / TRIALS)
    floor = 0.0000768
    copies = ceil(-logratio / np.log1p(-0.05 * floor / (4 * 28)))
    return dict(
        tests=tests,
        trials=TRIALS,
        joint_miss=pp(loss + 1e-10),
        address_ideal=pp(1 - 4 * loss - 1e-10),
        address_both=pp(1 - 16 * loss - 1e-10),
        radiation_trials=copies,
        shear_errors=[pp(delta) for delta in (1e-4, 1e-3)],
        shear_lower=[pp(robust(loss, delta) - 1e-10) for delta in (1e-4, 1e-3)],
    )


def run(mounted=False):
    old, R, field, inv, amps = frame(mounted)
    src = prob.receiver.local.src
    norm, drift, error, wrong = [], [], [], []
    assert sum(np.linalg.norm(a) for a in amps) < 0.38
    a, b = amps
    assert max(np.linalg.norm(a + s * b) for s in (-1, 1)) < 0.27
    for j, u in enumerate(np.eye(26)):
        T, w, g = swap(u, R, field, inv)
        norm.extend(w)
        drift.extend(g)
        expected = BASIS[[j, j + 26]]
        error.append(np.max(abs(T[-2:] - expected)))
        bad = swap(u, R, field, inv, correct=False)[0][-2:]
        # Vacuum retained by an uncorrected oscillator, vacuum meter at start.
        wrong.append(1 - 2 / np.sqrt(np.linalg.det(bad @ bad.T + np.eye(2))))
    rows = []
    for trial in old["rows"]:
        n, sign = trial["age"], trial["sign"]
        a, b = amps
        b = sign * b
        products, again, phases, late = [], [], [], []
        for v, p in [(a, b), (b, a)]:
            raw, err = binary(v, p, R, n, inv)
            products.append(raw)
            error.append(err)
            again.append(np.cos(np.vdot(v, R**n * v).imag) ** 2)
            x, y = R**n * v, R ** (-6 * BLOCK) * v
            u, lam = phase_gate(x, y)
            T, w, g = swap(u, R, field, inv, lam)
            norm.extend(w)
            drift.extend(g)
            L = np.eye(26) + (lam - 1) * np.outer(u, u.conj())
            ideal = -BASIS.copy()
            ideal[:-2, :-2] = np.block([[L.real, -L.imag], [L.imag, L.real]])
            error.extend([np.max(abs(T - ideal)), np.max(abs(L @ x - y))])
            phases.append(np.angle(lam))
            late.append(signed_loss(v, p, R, n))
        rows.append(
            dict(
                age=n,
                sign=sign,
                products=products,
                phase=pp(phases),
                reopen=pp(again),
                late_min=pp(np.sum(late, axis=0).min() / 28),
            )
        )
    assert max(error) < 1e-9 and min(wrong) > 0
    assert min(r["late_min"] for r in rows) > 0
    assert np.min(old["min_schmidt"]) / old["unit"] > 0.0000768
    return {
        **{
            k: old[k]
            for k in (
                "release",
                "archive_sha256",
                "manifest_sha256",
                "contacts",
                "receiver",
                "half",
                "clock_price",
            )
        },
        "prior_sha256": src.digest(prior.FILE),
        "design_sha256": src.digest(HERE / "DESIGN.md"),
        "unit": UNIT,
        "block": BLOCK,
        "times": SLOTS.tolist(),
        "max_weight_sum": pp(max(norm)),
        "max_correction": pp(max(map(abs, drift))),
        "uncorrected_vacuum": pp(wrong),
        "error_below": 1e-9,
        "rows": rows,
        **budget(len(rows) * 27),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    opt = parser.parse_args()
    result = run(opt.mounted)
    if opt.write:
        FILE.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(FILE.read_bytes())
    print(
        {
            key: value
            for key, value in result.items()
            if key not in {"rows", "times", "uncorrected_vacuum"}
        }
    )
    print(result["rows"][8])
    print(min(r["late_min"] for r in result["rows"]), min(result["uncorrected_vacuum"]))
