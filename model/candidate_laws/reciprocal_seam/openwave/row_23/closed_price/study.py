"""Check the work of a moving charge and charge-conditional phase at fixed energy."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import networkx as nx

from .census import census, Meter
from ..local_threshold import study as prior
from ...row_04.receiver_first import measure as receiver

FILE = Path(__file__).with_name("result.json")
U = prior.U
src = prior.src
pp = prior.pp
CASES = ((19, 13), (20, 13), (21, 16), (22, 16))


def check_move(t, C, D, f, report):
    m = Meter(nx.Graph(t.seams))
    p = Fraction(report["price"])
    r = Fraction(m.exact[3, 3], m.den)  # grounded at 0
    assert p == (5 + r) / 18
    # Two relative local comparisons on different stationary inputs.
    J = np.zeros(len(t.seams), int)
    J[t.seams.index((0, 3))] = prior.swap_term(1, 4).flux
    q = -D @ D[4]
    assert q[0] == 1 and q[3] == 0
    E, F = [np.linalg.lstsq(D, u, rcond=None)[0] for u in (q, q + D @ J)]
    kick = abs(f.write @ J) ** 2 @ (f.phase - 1)
    Z = np.exp(kick - 1j * np.array([1, -1]) * (F @ F - E @ E) / 108)
    signs = pp(np.array([Z.real, Z.imag]).T)
    a, b = np.array(signs).T
    observed = -np.angle(a + 1j * b)
    assert abs(54 * (observed[0] - observed[1]) - float(r)) < 1e-10
    for h, a, b, c, i, j, k in report["winners"]:
        z = t.seams.index((i, j))
        assert not C[z].any() and max(abs(f.write[:, z])) < 1e-12
        q = np.zeros(80, int)
        q[h] = -3
        q[[a, b, c]] = 1
        E = D.T @ m.exact @ q
        assert 2 * E[z] == -k * m.den
        out = q + D[:, z] * k
        assert out[i] == q[j] and out[j] == q[i]
        assert np.array_equal(
            D.T @ m.exact @ out, E + k * m.den * np.eye(len(E), dtype=object)[z]
        )
        assert sum(E * E) == 18 * p * m.den**2
    # Move the colour at 12 to 11 before booking, keeping the negative at 0.
    # The field on the bridge is now -1, so the booking needs extra work.
    q = np.zeros(80, int)
    q[0] = -3
    q[[3, 11, 16]] = 1
    j = t.seams.index((0, 16))
    old = (D.T @ m.exact @ q)[j]
    assert old == -m.den
    control = Fraction(8 * old + 16 * m.den, 18 * m.den)
    assert control == Fraction(4, 9)
    return dict(
        resistance=str(r),
        contrasts=signs,
        bridge=[0, 16],
        before=-2,
        after=2,
        shifted=str(control),
    )


def bank(R, field, inv):
    # The receiver-first procedure extracts one line at a time. Independent
    # fresh meter per line. Work with the rotating axes at detector start.
    worst = 0.0
    for j in range(26):
        u = np.eye(26)[j]
        T, _, _ = receiver.swap(u, R, field, inv)
        expected = receiver.BASIS.copy()
        for k, meter_index in ((j, 52), (j + 26, 53)):
            expected[k] = -receiver.BASIS[meter_index]
            expected[meter_index] = receiver.BASIS[k]
        worst = max(worst, np.max(abs(T - expected)))
    assert worst < 1e-9


def forecast(pilot, angles, age, i, j):
    # Independently read one-count rotations and sharp pilot displacements.
    z = pilot * np.exp(-1j * angles * age)
    y = abs(z) ** 2
    common = np.exp(-y.sum(axis=-1) / 2)
    keep = common * (1 - y[:, :, i])
    cross = -common * z[:, :, j] * z[:, :, i].conj()
    return keep, cross * np.exp(1j * age * (angles[j] - angles[i]))


def signatures(spectrum, i, j):
    # Difference between the probabilities of the two balanced output waves.
    return (
        abs(spectrum[:, :, i] + spectrum[:, :, j]) ** 2
        - abs(spectrum[:, :, i] - spectrum[:, :, j]) ** 2
    ) / 2


def run(mounted=False):
    prev = json.loads(prior.FILE.read_bytes())
    t, c, A, D, _, sha = src.chart(1, mounted)
    assert prev["archive_sha256"] == sha and prev["manifest_sha256"] == src.PINS[0]
    f = prior.local.Field(c.toarray(), A, t.seams, 1)
    C = c.toarray().astype(int)
    census_result = census(t, C)
    bridge = check_move(t, C, D.toarray().astype(int), f, census_result)
    r = Fraction(census_result["price"])
    _, R, field, inv, standards = receiver.frame(mounted)
    bank(R, field, inv)
    n = prev["age"]
    angles = np.asarray(prev["angles"]) / U
    price = 2 * f.nu
    threshold = float(r)
    control = price > price[12] + threshold
    assert list(np.flatnonzero(control) + 1) == list(range(20, 27))
    source = [t.seams.index(tuple(x)) for x in prev["contacts"]]
    pilots = prior.old.words(*standards)
    d = prior.old.words(*(3 * f.write[:, source].T))
    rates = []
    for initial, out in CASES:
        i, j = initial - 1, out - 1
        keep, cross = forecast(pilots, angles, n, i, j)
        pred = (abs(cross) ** 2).mean(axis=1)
        # Joint amplitudes immediately after service, on all one-quantum outcomes.
        first = np.exp(-np.sum(abs(d) ** 2, axis=-1, keepdims=True) / 2) * (
            np.eye(26)[i] - d * d[:, :, i : i + 1].conj()
        )
        detected = first * R**n
        observed = (abs(detected[:, :, j]) ** 2).mean(axis=1)
        assert max(abs(observed - pred)) < 1e-13
        # Coherent terminal comparison, referred to the release axes.
        decoded = detected * np.exp(1j * angles * n)
        signed = signatures(decoded, i, j)
        assert np.max(abs(signed - 2 * (keep * cross).real)) < 5e-11
        # Exact-work counterfactual phase on the double-move sector only.
        changed = decoded.copy()
        changed[:, 3, control] *= -1
        tested = signatures(changed, i, j)
        assert np.all(abs(changed) == abs(decoded))
        assert np.max(abs(signed[:, :3] - tested[:, :3])) < 1e-14
        assert (
            np.max(abs(tested[:, 3] - (-1 if control[i] else 1) * signed[:, 3])) < 1e-13
        )
        p = observed
        # Calibrated unit detector row within eta on one-particle amplitudes.
        # Additional probability for unresolved other sectors/statistics.
        eta = 1e-5
        error = 2 * eta * np.sqrt(p) + eta**2 + 1e-8
        rows = dict(
            source=initial,
            out=out,
            drop=pp(price[i] - price[j]),
            release=pp((abs(first[:, :, j]) ** 2).mean(axis=1)),
            received=pp(p),
            prediction=pp(pred),
            error=pp(error),
            sign=pp(signed[:, 3]),
            forecast=pp((2 * (keep * cross).real)[:, 3]),
            control=pp(tested[:, 3]),
        )
        rates.append(rows)
    for old, new in zip(prev["rows"], rates[-2:], strict=True):
        assert new["received"] == old["observed"]
    assert max(max(r["error"]) for r in rates) < 83000
    assert min(abs(x) for row in rates[1:] for x in row["sign"]) > 8e8
    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        prior_sha256=src.digest(prior.FILE),
        seed=prev["seed"],
        unit=U,
        contacts=prev["contacts"],
        receiver=prev["receiver"],
        age=n,
        inventory=census_result,
        exchange=bridge,
        mode_error=pp(1e-5),
        extra=pp(1e-8),
        line_offset=13,
        onset=20,
        rows=rates,
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(out, indent=2) + "\n")
    assert out == json.loads(FILE.read_bytes())
    print(out["inventory"], out["rows"])
