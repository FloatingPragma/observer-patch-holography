"""Read the three admission rates from raw answers with no route or price input."""

import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.five_receivers import measure as m
from model.candidate_laws.duet.receipts import same

RECEIPT = Path(__file__).with_suffix(".json")


def off(a):
    return a - np.diag(np.diag(a))


def groups(a):
    # Separate the two eigenvalues by multiplicity alone.
    x = np.linalg.eigvals(a)
    distances = abs(x[None, :] - x[:, None])
    first = distances[0] < distances.max() / 2
    if first.sum() == 4:
        first = ~first
    if first.sum() != 2:
        raise ValueError("wrong multiplicity")
    u, v = x[first].mean(), x[~first].mean()
    if abs(u - v) < 1e-6 or np.max(abs(x - np.where(first, u, v))) > 1e-8 * abs(u - v):
        raise ValueError("inconsistent double and quadruple roots")
    return u, v


def read(base, yes, no):
    """Only matched frequencies. No amplitudes, positions or payment records."""
    # Use the very same numerical units in all three arms. Absolute row
    # probabilities fall by many orders of magnitude with extra contacts.
    norms = np.linalg.norm(base, axis=1)[:, None]
    base, yes, no = base / norms, yes / norms, no / norms

    def divide(z):
        return np.linalg.solve(base.T, z.T).T

    a, b = divide(yes), divide(no)
    if np.linalg.norm(off(b)) < 1e-10 * np.linalg.norm(b):
        raise ValueError("no gain comparison")
    t = np.vdot(off(b), off(a)) / np.vdot(off(b), off(b))
    g = a - t * b
    if np.linalg.norm(off(g)) > 1e-8 * np.linalg.norm(g):
        raise ValueError("changed detector")
    if min(abs(np.diag(g))) < 1e-10 * np.linalg.norm(g):
        raise ValueError("degenerate comparison")
    a, b = a / np.diag(g)[:, None], b / np.diag(g)[:, None]
    y0, y1 = groups(a)
    n0, n1 = groups(b)
    # The same four-dimensional subspace must serve both replies.
    p = (a - y0 * np.eye(6)) / (y1 - y0)
    q = (b - n0 * np.eye(6)) / (n1 - n0)
    for candidate in (q, p @ p):
        np.testing.assert_allclose(candidate, p, rtol=1e-8, atol=1e-8)
    z, w = y1 / y0, n1 / n0
    assert abs(w.imag) < 1e-10 and 0 < w.real < 1 < abs(z)
    p0 = float((1 - w.real**2) / (abs(z) ** 2 - w.real**2))
    p1 = float(p0 * abs(z) ** 2)
    odds = abs(y0 / n0) ** 2 * (1 - p0) / p0
    upper = float(odds / (1 + odds))
    beta = float(np.log(p1 / p0))
    angle = float(-np.angle(z))
    return dict(
        p0=p0,
        p1=p1,
        upper=upper,
        slope=beta,
        angle=angle,
        price=float(-np.log(p0) / beta),
        price_gap=float(np.log(upper / p0) / beta),
        phase_gap=float(np.angle(y0 / n0) / angle),
    )


def expose(path, sign, with_upper=False):
    ans = []
    upper = []
    for extra in ("", "R", "W"):
        prob, lottery, _ = m.table(path, sign, extra)
        if extra:
            m.native(path, sign, extra, prob, [(3, 7)])
        ans.append(m.complex_rows(prob) * lottery[:, None])
        upper.append(prob[:, 4].mean(axis=1) * lottery)
    return (ans, np.array(upper)) if with_upper else ans


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    out = {}
    for sign in (1, -1):
        records = {}
        for path, extra in m.routes():
            if extra:
                continue
            key = "".join(map(str, path))
            tables = expose(path, sign)
            data = read(*tables)
            turns = np.zeros(5, int)
            for a, b in zip(path, path[1:]):
                if b == (a + 1) % 5:
                    turns[a] += 1
                else:
                    turns[b] -= 1
            price = (m.Q2 - int(turns @ turns)) / 2
            np.testing.assert_allclose(
                [
                    data["price"],
                    data["slope"],
                    data["angle"],
                    data["price_gap"],
                    data["phase_gap"],
                ],
                [price, 1 / 16, 1 / 16, m.law.GAMMA, m.law.GAMMA],
                rtol=0,
                atol=1e-8,
            )
            if key == "0432104012":
                base, yes, no = tables
                # Archive a challenge with no amplitudes from the simulator.
                # Every real number here is a scaled difference of joint rates.
                packed = np.stack(tables) / np.linalg.norm(base)
                records["challenge"] = dict(
                    real=packed.real.tolist(), imag=packed.imag.tolist()
                )
                # Stable mismatched gains and arbitrary common input mixing.
                scale = np.linspace(0.2, 1, 6)[:, None]
                mix = np.roll(np.eye(6), 1, axis=0) + 0.2j * np.eye(6)
                recalibrated = read(base @ mix, scale * yes @ mix, scale * no @ mix)
                for k, v in data.items():
                    assert abs(recalibrated[k] - v) < 1e-8
                # Distinct readout after one reply. A global phase escapes
                # this check but biases the absolute upper angle.
                changed = yes.copy()
                changed[0] *= 1j
                try:
                    read(base, changed, no)
                except ValueError:
                    pass
                else:
                    raise AssertionError("row drift accepted")
                shifted = read(base, yes * np.exp(0.01j), no)
                assert abs(shifted["phase_gap"] - data["phase_gap"] - 0.16) < 1e-8
                assert abs(shifted["price_gap"] - data["price_gap"]) < 1e-8

                # A different slope for the lower two ready phases also
                # survives the rank check. Its mismatch is observable.
                prob, lottery, _ = m.table(path, sign, "R", score_phase=-0.01)
                changed = read(base, m.complex_rows(prob) * lottery[:, None], no)
                assert abs(changed["angle"] - changed["slope"] - 0.01) < 1e-8
            records[key] = {k: round(x, 7) for k, x in data.items()}
        assert records["01040"] == records["04010"]
        assert records["0123401"]["p0"] > records["0432121"]["p0"] + 0.08
        out[str(sign)] = records
    return out


def verify():
    result = collect()
    assert same(result, json.loads(RECEIPT.read_text()))
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        RECEIPT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(verify()["1"]["0432104012"])
