"""Separate a charge-dependent phase from a hidden two-quantum response."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations_with_replacement
from pathlib import Path
from math import comb
import json

import numpy as np

from ..closed_price import study as prev
from ..price_spectrum.coverage import PRIME, rank_mod
from ...row_13.radiation_exchange import spectrum


FILE = Path(__file__).with_name("result.json")
src, pp, U = prev.src, prev.pp, prev.U
S, T, V = 82, 37, 78
# Fixed after rank-revealing selection on the enrolled graph.
OTHERS = [
    [84, 51, 91, 72, 57, 44, 103, 56, 75, 64, 17],
    [12, 3, 16, 66, 22, 24, 13, 69, 43, 83, 75, 86, 20, 42],
]
PAIRS = [(s, t) for s, others in zip([S, T], OTHERS, strict=True) for t in others]
AGES = (0, 1, 2, 13, 37)


def locality(t, C, A, f, contacts, poly):
    assert [t.seams[i] for i in [S, T, V]] == [(52, 56), (24, 62), (49, 51)]
    for a, b in [*PAIRS, (S, T), (S, V), *((S, q) for q in contacts)]:
        assert set(t.seams[a]).isdisjoint(t.seams[b])
        assert not np.any(C[a] * C[b])
    assert spectrum.certify(poly) == [[2, 25, 25], [52]]
    assert np.any(C[S]) and rank_mod(C[[T, V]]) == 2
    corners = np.rint(A * 6).astype(int)
    assert np.max(abs(corners / 6 - A)) < 1e-13
    inv = np.array([6 * pow(int(n), -1, PRIME) % PRIME for n in corners])
    K = (C * inv) @ C.T % PRIME
    seq = K.copy()
    matrix = []
    for j in range(26):
        matrix.append([seq[a, b] for a, b in [*PAIRS, (S, S)]])
        seq = seq @ K % PRIME
    M = np.array(matrix).T
    assert rank_mod(M[:-1]) == 25 and rank_mod(M) == 26
    F = f.field
    i, j = np.triu_indices(26, 1)
    each = np.stack(
        [np.column_stack((F[S, i] * F[t, j], F[S, j] * F[t, i])) for t in (T, V)],
        axis=1,
    )
    assert np.min(np.linalg.svd(each, compute_uv=False)) > 0.0012
    assert min(abs(F[S]) * np.linalg.norm(F[[T, V]], axis=0)) > 0.025
    # Use 25 separated vacuum kicks and one local kick for the witness.
    rows = np.array([F[a] * F[b] for a, b in [*PAIRS, (S, S)]])
    z = F[S] ** 2
    r = f.phase
    weight = z / r.real
    coefficients = np.linalg.solve(rows.T, -weight * r.imag)
    assert sum(abs(coefficients)) < 3.332 and min(weight) > 0.00171
    response = rows @ r.imag
    covariance = float(z @ r.real)
    # Signed mean derivative divided by two, from the direct field step.
    exact = -3 * (C / A) @ C.T
    assert max(abs(response - [exact[a, b] for a, b in [*PAIRS, (S, S)]])) < 2e-13
    assert abs(sum(weight) - covariance + coefficients @ response) < 1e-12
    # Worst line, using errors in the signed kicks and local correlation.
    bound = np.sqrt(2 * 4.332e-8 / 0.00171)
    assert bound < 0.00712
    return dict(
        seams=[list(t.seams[q]) for q in (S, T, V)],
        checks=OTHERS,
        prime=PRIME,
        ranks=[25, 26],
        kick=pp(response),
        local_real=pp(covariance),
        coefficients=pp(coefficients),
        weight_sum=pp(weight.sum()),
        min_weight=pp(min(weight)),
        tolerance=pp(1.0e-8),
        radius=pp(0.00712),
    )


def gains(d, prices, cut):
    # The two signs applied on every odd appointment, to the same writes.
    p = abs(d) ** 2
    a = p.sum()
    pair = 1 - 2 * np.exp(-a) * (a + a * a / 2)
    assert 3 * prices[0] > cut
    probs = np.zeros_like(prices)
    terms = 0
    for n in range(3):
        for word in combinations_with_replacement(range(26), n):
            total = sum(prices[k] for k in word)
            if total <= cut:
                prob = np.exp(-a) * np.prod([p[k] for k in word])
                if n == 2 and word[0] == word[1]:
                    prob /= 2
                probs += prob * (total + prices > cut)
                terms += 1
    assert terms == 24
    return pair, 1 - 2 * probs


def mixed_pilot(f, cut, audit, contacts):
    # Geometric populations on every line. No controller sees which pulse.
    q = 1 / 64
    factor = (1 - q) ** 27
    V = f.field[S] ** 2
    weight = V / f.phase.real
    rows = np.array([f.field[a] * f.field[b] for a, b in [*PAIRS, (S, S)]])
    c = np.linalg.solve(rows.T, -weight * f.phase.imag)
    pair = 1 - 2 * factor * sum(comb(25 + k, k) * q**k * (1 + k / 26) for k in (1, 2))
    gate = np.ones(26)
    for n in range(3):
        for word in combinations_with_replacement(range(26), n):
            total = sum(2 * f.nu[k] for k in word)
            if total <= cut:
                gate -= (
                    2
                    * factor
                    * q**n
                    * (np.bincount(word, minlength=26) + 1)
                    * (total + 2 * f.nu > cut)
                )
    readings = []
    for profile in [np.ones(26), gate, pair * np.ones(26)]:
        z = f.phase * profile
        kick = rows @ z.imag
        raw = V @ z.real * (1 + q) / (1 - q)
        loss = sum(weight) - raw * (1 - q) / (1 + q) + c @ kick
        assert abs(loss - weight @ (1 - profile)) < 1e-11
        readings.append(dict(raw=pp(raw), kick=pp(kick), loss=pp(loss)))
    assert readings[0]["kick"] == audit["kick"] and readings[0]["loss"] == 0
    assert min(x["loss"] for x in readings[1:]) > U
    p = abs(prev.prior.old.words(*(3 * f.write[:, contacts].T))) ** 2
    assert np.max(p) < q and np.max(p.sum(axis=2)) < 0.072 and np.max(p / weight) < 6
    assert 2 * np.sqrt(0.072 * 2 * 4.332e-8 / factor) < 0.000196
    assert 6 * 2 * 4.332e-8 / factor < 8e-7
    return dict(
        denominator=64, readings=readings, bill_error=pp(0.000196), miss=pp(8e-7)
    )


def signals(t, f, contacts, old):
    r = f.phase
    prices = 2 * f.nu
    cut = prices[old["line_offset"] - 1] + float(Fraction(old["inventory"]["price"]))
    assert list(np.flatnonzero(prices > cut) + 1) == list(range(20, 27))
    # Pilot is local. The launch below uses full seam writes, including charge.
    pilot = prev.prior.old.transfer.detector(f, contacts, S)[-1]
    clock = json.loads(prev.prior.FILE.read_bytes())
    rot = np.exp(-1j * np.array(clock["angles"]) / U)
    cases = []
    for sign in (1, -1):
        ref = prev.prior.old.words(*pilot)[(1 - sign) // 2]
        J = np.zeros((105, 4))
        J[contacts[0], [1, 3]] = 3
        J[contacts[1], [2, 3]] = sign * 3
        E = J.copy()
        flux = np.zeros((27, 4))
        d = (f.write @ J).T
        assert np.max(abs(ref - d)) < 1e-12
        pair, step = gains(d[-1], prices, cut)
        rows = []
        for n in range(max(AGES) + 1):
            if n in AGES:
                forecast = 2 * ((rot**n - 1) * ref).real @ f.field[S]
                assert max(abs(E[S] - forecast)) < 2e-9
                assert abs(E[S, 3] - E[S, 2] - E[S, 1]) < 1e-13
                bright = 2 * f.field[S] * (d[-1] * r**n).real
                # Conditional phase on 11 alone. Keep all four address reports.
                lost = np.array([bright @ (step - 1), bright.sum() * (pair - 1)]) * (
                    n % 2
                )
                observed = E[S].copy()
                assert abs(observed[-1]) < 0.09
                rows.append(
                    dict(
                        age=n,
                        mean=pp(observed),
                        predicted=pp(forecast),
                        controlled=pp(observed[-1] + lost),
                        mixed=pp(lost),
                    )
                )
            flux -= f.c.T @ E / 3
            E += f.c @ (flux / f.area[:, None]) / 3
        assert min(abs(np.array(rows[1]["mixed"]))) > 7e8
        assert min(abs(np.array(rows[3]["mixed"]))) > 4e9
        cases.append(
            dict(
                orientation=sign,
                occupancy=pp(np.sum(abs(d[-1]) ** 2)),
                gate=pp(step),
                even=pp(pair),
                rows=rows,
            )
        )
    return cases


def run(mounted=False):
    prev_data = json.loads(prev.FILE.read_bytes())
    t, c, A, _, _, sha = src.chart(1, mounted)
    assert (
        sha == prev_data["archive_sha256"]
        and prev_data["manifest_sha256"] == src.PINS[0]
    )
    assert prev_data["prior_sha256"] == src.digest(prev.prior.FILE)
    poly, check = spectrum.polynomial(mounted)
    assert check == sha
    f = prev.prior.local.Field(c.toarray(), A, t.seams, 1)
    contacts = [t.seams.index(tuple(x)) for x in prev_data["contacts"]]
    audit = locality(t, c.toarray().astype(int), A, f, contacts, poly)
    cases = signals(t, f, contacts, prev_data)
    mixed = mixed_pilot(
        f,
        2 * f.nu[12] + float(Fraction(prev_data["inventory"]["price"])),
        audit,
        contacts,
    )
    return dict(
        release=src.native.RELEASE,
        seed=prev_data["seed"],
        archive_sha256=sha,
        manifest_sha256=src.PINS[0],
        prior_sha256=src.digest(prev.FILE),
        unit=U,
        contacts=prev_data["contacts"],
        receiver=prev_data["receiver"],
        locality=audit,
        mixed=mixed,
        cases=cases,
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
    for c in out["cases"]:
        print(c["orientation"], c["rows"])
