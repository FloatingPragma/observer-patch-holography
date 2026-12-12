"""Odd direction readings on eight address sectors and all transverse occupations."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
import json
from math import ceil, factorial, sqrt
from pathlib import Path
import sys

import numpy as np

from ..independent_offset.study import chart, src
from ...row_13.radiation_exchange import spectrum
from ...row_04.ordinary_signal import measure as meter

HERE = Path(__file__).resolve().parent
UNIT = 10**14
WINDOW = 2**44
AGES = [0, 1, 32, 455, 909, 1364]
PAIR = (52, 56)


def rounded(x):
    return round(float(x), 10)


def angles(field, coefficients):
    """Enclose each rotation phase to 5/UNIT by exact rational arithmetic."""

    def poly(x):
        r = 0
        for c in coefficients:
            r = r * x + c
        return r

    def sine(x, terms):
        return sum(
            (-1) ** j * x ** (2 * j + 1) / factorial(2 * j + 1) for j in range(terms)
        )

    nominal = [int(round(a * UNIT)) for a in -np.angle(field.phase)]
    assert len(nominal) == 26 and min(np.diff(nominal)) > 10
    assert len(coefficients) == 53 and not any(coefficients[1::2])
    for t in nominal:
        lo, hi = F(t - 5, UNIT), F(t + 5, UNIT)
        assert 0 < lo < hi < F(11, 10)
        # Primitive polynomial evaluated at two points bracketing e=6 sin(theta).
        floor = int(sine(lo, 11) * 6 * UNIT) + 1
        top = int(sine(hi, 12) * 6 * UNIT)
        assert 2 * UNIT < floor < top < 6 * UNIT
        assert poly(F(floor, UNIT)) * poly(F(top, UNIT)) < 0
    return nominal


def finite(theta, prices):
    all_words = []
    rows = []
    for n in range(4):
        for occ in combinations_with_replacement(range(26), n):
            for k, w in enumerate(prices):
                all_words.append(
                    (int(w * UNIT / 6) + sum(theta[i] for i in occ), k, occ)
                )
        all_words.sort()
        assert all_words[-1][0] - all_words[0][0] < 314 * UNIT // 100
        d, u, v = min((b[0] - a[0], a, b) for a, b in zip(all_words, all_words[1:]))
        safe = d - 2 * (5 * n + 1)
        assert safe > 0
        rows.append(
            dict(
                max_quanta=n,
                size=len(all_words),
                lower_units=safe,
                nearest=[[j, [i + 1 for i in word]] for _, j, word in (u, v)],
            )
        )
    # Two independent budgets, conditional on the mean or just the exact work cap.
    window = F(44 * UNIT, 7 * WINDOW * safe)
    caps = []
    for mean in (0.065, 0.136):
        tail = mean**4 / 24
        caps.append(
            dict(
                mean=mean,
                tail=ceil(tail * 1e12) / 1e12,
                limit=ceil((float(window) + 2 * sqrt(tail)) * 1e8) / 1e8,
            )
        )
    return dict(unit=UNIT, gaps=rows, window=WINDOW, limits=caps)


def sources(t, m, D, f, old):
    rows = []
    prices = []
    writes = []
    shifts = []
    for i, layout in enumerate((src.MAIN, src.REVERSE)):
        _, record, e = src.open_source(t, D, m, layout)
        for key in src.KEYS:
            saved = old["charts"][i]["branches"][key]
            q, J = record[key]
            steady = F(int(q @ m.exact @ q), 18 * m.den)
            initial = e + m.den * J.astype(object)
            full = F(int(initial @ initial), 18 * m.den**2)
            assert steady == F(saved["price"]) and 0 <= full - steady < F(272, 1000)
            x = f.write @ J
            a = abs(x) ** 2
            assert abs(2 * f.nu @ a - float(full - steady)) < 1e-11
            assert sum(a) < 0.065
            writes.append(x)
            u, v = PAIR
            shifts.append(float(F(int((m.exact[u] - m.exact[v]) @ q), m.den)))
            prices.append(steady)
            rows.append(
                dict(
                    which="AB"[i] + key, steady=str(steady), occupation=rounded(sum(a))
                )
            )
    assert len(set(prices)) == 8
    return rows, prices, np.array(writes), np.array(shifts)


def native(f, r, writes, shifts):
    phase = np.outer(meter.SLOTS, -np.angle(f.phase))
    A = np.column_stack(
        [abs(r) * np.cos(phase), abs(r) * np.sin(phase), np.ones(len(phase))]
    )
    G = np.linalg.inv(A)
    W = (np.outer(G[24], G[51]) - np.outer(G[50], G[25])) / 2
    assert abs(W).sum() < 5
    vacuum = A[:, :52] @ A[:, :52].T
    turns = []
    for n in AGES:
        z = writes * f.phase**n * np.sign(r)
        h = 2 * (z.real @ A[:, :26].T + z.imag @ A[:, 26:52].T) + shifts[:, None]
        measured = []
        for mean in h:
            M = vacuum + np.outer(mean, mean)
            measured.append(np.sum(W * M.round(12)))
        assert max(abs(measured - 2 * (z[:, 24].conj() * z[:, 25]).imag)) < 1e-10
        turns.append(np.reshape(measured, (2, 2, 2)).mean(axis=1).ravel())
    return dict(
        weight=rounded(abs(W).sum()),
        ages=AGES,
        currents=[[rounded(x) for x in row] for row in turns],
        slots=meter.SLOTS.tolist(),
    )


def motion(t, f, theta, writes, shifts):
    a, b = min(combinations(range(26), 2), key=lambda s: theta[s[1]] - theta[s[0]])
    assert (a, b) == (24, 25)
    assert min(theta[i + 1] - theta[i] for i in range(24)) > theta[b] - theta[a] + 20
    j = t.seams.index(PAIR)
    r = f.field[j]
    u, v = abs(r[a]), abs(r[b])
    gap = (theta[b] - theta[a]) / UNIT
    K = sum(f.nu[[a, b]])
    groups = []
    for n in AGES:
        d = f.phase**n
        blank = shifts + 2 * (writes * d @ r).real
        raw = ((r @ r) + blank**2).reshape(2, 4).mean(axis=1)
        changes = []
        signals = []
        for count in (1, 2):
            readings = []
            for sign in (+1, -1):
                psi = np.zeros(26, complex)
                psi[a] = np.sign(r[a]) / np.sqrt(2)
                psi[b] = 1j * sign * np.sign(r[b]) / np.sqrt(2)
                z = d * psi
                # Electric squares with all four launch displacements per layout.
                answer = (r @ r) + blank**2 + 2 * count * abs(r @ z) ** 2
                change = answer - ((r @ r) + blank**2)
                assert np.ptp(change) < 1e-11
                readings.append(rounded(change.mean()))
                # Work above the ordinary launch on each independent comparison.
                work = (abs(writes * d) ** 2 + count * abs(z) ** 2) @ (2 * f.nu)
                assert (
                    max(abs(work - abs(writes) ** 2 @ (2 * f.nu) - count * K)) < 1e-11
                )
                handed = (
                    2 * count * (z[a].conjugate() * z[b]).imag * np.sign(r[a] * r[b])
                )
                assert abs(handed - sign * count * np.cos(gap * n)) < 2e-10
            changes.append(readings)
            signals.append(rounded((readings[0] - readings[1]) / (4 * u * v * count)))
        groups.append(
            dict(
                age=n,
                raw=[
                    [rounded(x), rounded(x + changes[0][0]), rounded(x + changes[0][1])]
                    for x in raw
                ],
                excess=changes,
                sine=signals[0],
                direction=rounded(np.cos(gap * n)),
            )
        )
    assert groups[2]["direction"] > 0.99 and groups[4]["direction"] < -0.99999
    assert groups[3]["sine"] > 0.99999 and groups[-1]["sine"] < -0.99999
    recovered = []
    for m, h in ((0, 3), (4, 5)):
        x, y = groups[m], groups[h]
        z = 455 * gap
        sine = [
            (sum(row[1] - row[2] for row in w["raw"]) / (8 * u * v)) for w in (x, y)
        ]
        estimate = (sine[1] - sine[0] * np.cos(z)) / np.sin(z)
        assert abs(x["direction"] - estimate) < 1e-8
        recovered.append(rounded(estimate))
    contrast = 4 * u * v
    floor = F(theta[b] - theta[a] - 10, UNIT)
    step = floor - floor**3 / 24
    return dict(
        receiver=list(PAIR),
        native=native(f, r, writes, shifts),
        recovered=recovered,
        lines=[a + 1, b + 1],
        gain=[rounded(u), rounded(v)],
        contrast=rounded(contrast),
        rotation_gap=rounded(gap),
        drift_lower=int(step * 10**10) / 10**10,
        work=[rounded(K), rounded(2 * K)],
        control=rounded(u * u + v * v),
        windows=groups,
    )


def run(mounted=False):
    t, m, D, f, archive = chart(mounted)
    raw = (src.HERE / "result.json").read_bytes()
    old = json.loads(raw)
    assert (
        old["manifest_sha256"] == src.prior.loc.src.PINS[0]
        and old["archive_sha256"] == archive
    )
    spec = (spectrum.HERE / "spectrum.json").read_bytes()
    earlier = json.loads(spec)
    poly, pin = spectrum.polynomial(mounted)
    assert pin == archive and earlier["archive_sha256"] == pin
    assert list(map(int, poly.all_coeffs())) == list(map(int, earlier["coefficients"]))
    assert spectrum.certify(poly) == [[2, 25, 25], [52]]
    theta = angles(f, list(map(int, poly.all_coeffs())))
    rows, prices, writes, shifts = sources(t, m, D, f, old)
    return dict(
        release=old["release"],
        manifest_sha256=old["manifest_sha256"],
        archive_sha256=archive,
        prior_sha256=sha256(raw).hexdigest(),
        spectrum_sha256=sha256(spec).hexdigest(),
        seed=2026120113,
        preparations=rows,
        **finite(theta, prices),
        **motion(t, f, theta, writes, shifts),
    )


if __name__ == "__main__":
    data = json.dumps(run("--mounted" in sys.argv), indent=2) + "\n"
    path = HERE / "result.json"
    if "--write" in sys.argv:
        path.write_text(data)
    assert path.read_text() == data
    print(data)
