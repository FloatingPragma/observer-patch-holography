"""Two local returns after a public launch and one calibrated remote pointer."""

import argparse
import json
from fractions import Fraction
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from ...row_23.private_transfer import study as prev

HERE = Path(__file__).resolve().parent
FILE = HERE / "result.json"
UNIT = 10**10
SEED = 2026121304
N = 100000
ERR = 1e-8
PHASES = np.array([1, -1, 1j, -1j])


def pp(v):
    return np.rint(UNIT * np.asarray(v)).astype(np.int64).tolist()


def characteristic(*applied):
    """Matrix element of successive displacements on vacuum and each single line."""
    total = np.zeros_like(applied[0])
    phase = 0.0
    for x in applied:
        phase += np.vdot(total, x).imag
        total += x
    power = abs(total) ** 2
    return np.exp(1j * phase - power.sum() / 2) * np.r_[1.0, 1 - power]


def pointer(contacts, k, sign, n, price, rotor, reader, inverse, alternate=None):
    """Read blank times a signed pointer on four phase settings, for either other arm."""
    a, b = contacts[k], contacts[1 - k]
    goal = (1 - rotor) * a
    # i w^T conjugate(A) is the Weyl argument for exp(i sum w_t E(t)).
    w = np.r_[0, goal.imag, -goal.real] @ inverse
    xi = 1j * (w @ reader.conj())
    assert abs(w.sum()) < 1e-12 and np.max(abs(xi - goal)) < 1e-12
    tau = np.vdot(a, rotor * a).imag
    rotation = rotor if alternate is None else alternate
    raw = []
    checks = []
    for y in (0, 1):
        theta = sign * (1 - 2 * y) * n * price / 12
        # The amplitude at the source blank is 1/sqrt(2) on each arm,
        # while each address word starts with amplitude 1/2.
        F = np.zeros((4, 27), complex)
        for h in (0, 1):
            for g in (0, 1):
                word = characteristic(
                    rotation * (h * a + y * b),
                    -h * a,
                    xi,
                    g * a,
                    -rotation * (g * a + y * b),
                )
                F += (
                    np.outer(PHASES**h * PHASES.conj() ** g, word)
                    * np.exp(1j * (h - g) * theta)
                    / 8
                )
        recovered = PHASES.conj() @ F
        checks.append((recovered * np.exp(-1j * (theta + tau))).real)
        raw.append([pp(np.array([u.real, u.imag])) for u in F[:, 0]])
    score = np.sum(checks, axis=0)
    if alternate is None:
        assert max(abs(score - 1)) < 1e-10
    return score, raw, float(sum(abs(w)))


def coefficients(contacts):
    a, b = contacts
    x = [0 * a, a, b, a + b]
    H = np.array([[characteristic(u, -v) for u in x] for v in x])
    assert abs(H.imag).max() < 1e-11
    return np.linalg.eigvalsh(H.real.transpose(2, 0, 1) / 4)


def signals(contacts, rotor, sign, omega):
    # Conditional moved-versus-stayed amplitude for each partner report y.
    p = abs(contacts) ** 2
    z = (1 - rotor) * contacts
    v = np.exp(-np.sum(abs(z) ** 2, axis=1) / 2)[:, None] * np.column_stack(
        (np.ones(2), 1 - abs(z) ** 2)
    )
    phi = -2 * omega + 2 * ((contacts[0].conj() * contacts[1]).real @ rotor.imag)
    theta = omega + p @ rotor.imag
    h = np.stack([v * np.exp(1j * (theta + y * phi))[:, None] for y in (0, 1)])
    signs = sign * (h[0] - h[1]).imag / 2
    local = (h[0] + h[1]) / 2
    return signs, local, h, phi


def sample(rng, signs):
    counts = rng.binomial(N, (1 + signs) / 2)
    return counts.tolist(), float((counts.sum(axis=0) / N - 1).min())


def evaluate(f, contacts, sign, n, price, reader, inverse):
    r = f.phase**n
    omega = sign * n * price / 12
    S, local, h, phi = signals(contacts, r, sign, omega)
    scores, weights, late, raw = [], [], [], []
    for k in (0, 1):
        score, record, norm = pointer(contacts, k, sign, n, price, r, reader, inverse)
        raw.append(record)
        weights.append(norm)
        scores.append(score)
        late.append(
            pointer(contacts, k, sign, n, price, r, reader, inverse, r * f.phase)[0]
        )
    assert np.min(scores) > 1 - 1e-10
    no_bill = signals(contacts, r, sign, 0)[0].sum(0)
    return (
        dict(
            age=int(n),
            sign=sign,
            phase=pp(phi),
            vacuum=pp(S[:, 0]),
            worst=pp(S.sum(0).min()),
            local=pp(abs(local[:, 0])),
            echo=pp(np.stack([h[:, :, 0].real, h[:, :, 0].imag])),
            no_bill=pp(max(abs(no_bill))),
            late=pp(np.max(np.mean(late, axis=0))),
            pointer_norm=pp(max(weights)),
            checks=pp(np.min(scores, axis=1)),
        ),
        S,
        raw,
    )


def run(mounted=False):
    src = prev.receiver.local.src
    t, c, A, D, _, sha = src.chart(1, mounted)
    old = json.loads(prev.FILE.read_bytes())
    prior = json.loads(prev.charges.FILE.read_bytes())
    assert sha == old["archive_sha256"] and old["manifest_sha256"] == src.PINS[0]
    assert old["prior_sha256"] == src.digest(prev.charges.FILE)
    f = prev.receiver.local.Field(c.toarray(), A, t.seams, 1)
    i, j = [t.seams.index(tuple(pair)) for pair in old["contacts"]]
    r = t.seams.index(tuple(old["receiver"]))
    inverse, _, _, (a, b) = prev.detector(f, [i, j], r)
    reader = f.field[r] * f.phase[None, :] ** prev.receiver.SLOTS[:, None]
    price = float(Fraction(prior["pair"]["static_cross"]))
    T = round(6 * pi / price)
    full = round(12 * pi / price)
    ages = sorted({*prev.WAITS, 5, T, T + 1, full, full + 1, 262144, 262145})
    assert abs(price + 4 * f.nu @ (a.conj() * b).real) < 1e-10
    rng = np.random.default_rng(SEED)
    records = []
    counts = []
    half = []
    raw = []
    gram = []
    for s in (1, -1):
        contacts = np.array([a, s * b])
        gram.append(coefficients(contacts)[:, 0])
        for n in ages:
            row, signs, F = evaluate(f, contacts, s, n, price, reader, inverse)
            records.append(row)
            if n == T:
                nums, floor = sample(rng, signs)
                counts.append(nums)
                half.append(floor)
                raw.append(F)
    delta = sqrt(2 * log(2 * 108 / 0.01) / N)
    p = abs(np.array([a, b])) ** 2
    limit = (
        np.exp(-2 * p.sum(1))
        * np.cos(p.sum(1) + 2 * sum(abs(a * b)) + price / 24)
        * (1 - 4 * p.max(1))
    )
    assert min(half) - delta > 0.94 and sum(limit) > 1.79
    floor = 7.68e-5
    assert np.min(gram) > floor
    # Two independent sign averages for each of two reports and four phases.
    failure = 8 * sqrt(2) * ERR + 53 * ERR + 2e-9
    assert failure < floor
    return dict(
        release=old["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        prior_sha256=src.digest(prev.FILE),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        contacts=old["contacts"],
        receiver=old["receiver"],
        seed=SEED,
        unit=UNIT,
        clock_price=prior["pair"]["static_cross"],
        half=T,
        full=full,
        power=pp(p),
        cross=pp((a.conj() * b).real),
        angles=pp(-np.angle(f.phase)),
        envelope=pp(limit),
        rows=records,
        trials=N,
        counts=counts,
        confidence=0.99,
        allowance=pp(delta),
        bell_lower=pp(min(half) - delta - 1e-9),
        joint_raw=raw,
        min_schmidt=pp(gram),
        sign_error=ERR,
        loss_upper=pp(failure + 1e-10),
        address_lower=pp(1 - 4 * failure - 1e-9),
        address_both=pp(1 - 16 * failure - 1e-9),
        radiation_both=pp(1 - 4 * failure / floor - 1e-8),
        radiation_lower=pp(1 - failure / floor - 1e-8),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--mounted", action="store_true")
    opt = parser.parse_args()
    receipt = run(opt.mounted)
    if opt.write:
        FILE.write_text(json.dumps(receipt, indent=2) + "\n")
    assert receipt == json.loads(FILE.read_bytes())
    for name in ("half", "full", "bell_lower", "address_lower", "radiation_lower"):
        print(name, receipt[name])
