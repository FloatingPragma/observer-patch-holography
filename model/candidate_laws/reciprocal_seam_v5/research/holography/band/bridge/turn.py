"""Exact interval check of two settings on a supplied arrival comparison."""

import argparse
import json
from hashlib import sha256
from itertools import combinations

import numpy as np
from flint import acb, acb_mat, arb, ctx

from model.candidate_laws.reciprocal_seam.coupled.native import HERE as TABLES
from model.candidate_laws.reciprocal_seam_v4 import delivery
from model.candidate_laws.reciprocal_seam_v5 import dynamics
from model.candidate_laws.reciprocal_seam_v5.research.holography.band.orientation import (
    ORDERS,
    calibration,
)
from model.experiments.joined_seam.current_epoch import ROOT, oriented_cell_frames

from .passage import HERE

TRIAL = 110
BLADES = (4, 12)


def frame(exact):
    def number(q):
        alt = q.xreplace({ROOT: -ROOT})
        a = (q + alt).simplify() / 2
        b = ((q - alt) / (2 * ROOT)).simplify()
        return arb(str(a)) + arb(5).sqrt() * arb(str(b))

    values = [[number(e) for e in row] for row in exact.T.tolist()]
    length = sum(x * x for x in values[0]).sqrt()
    return [[x / length for x in row] for row in values]


def pulse(v, w, angle):
    """Clockwise colour and conjugate weak exposure of the registered pulse."""
    x, y, z = v
    a, b, c = w
    i = acb(0, 1)
    cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    phase = acb(angle.cos(), angle.sin())
    M = acb_mat(5, 5)
    for p in range(3):
        for q in range(3):
            delta = int(p == q)
            M[p, q] = delta + (phase - 1) * (delta - v[p] * v[q] - i * cross[p][q]) / 2
    Q = [[1 + c, a - i * b], [a + i * b, 1 - c]]
    for p in range(2):
        for q in range(2):
            M[3 + p, 3 + q] = int(p == q) + (phase.conjugate() - 1) * Q[p][q] / 2
    return M


def unit():
    return acb_mat([[int(i == j) for j in range(5)] for i in range(5)])


def turns(v, perms):
    # Exact Gram preservation establishes orthogonality. The interval
    # determinant below then decides its sign. The directed pair (0,1)
    # has only 60 images and fixes an oriented orthogonal map uniquely.
    frame_matrix, _ = oriented_cell_frames()
    gram = np.array(
        (frame_matrix.T * frame_matrix).applyfunc(lambda x: x.expand()).tolist(),
        dtype=object,
    )
    assert np.count_nonzero(gram == gram[0, 1]) == 60
    assert len({tuple(row[:2]) for row in perms[::2]}) == 60
    for index, perm in enumerate(perms[::2]):
        assert np.array_equal(gram[np.ix_(perm, perm)], gram)
        # Four is the tight frame constant. T sends v_i to v_{perm(i)}.
        T = unit()
        for a in range(3):
            for b in range(3):
                T[a, b] = sum(v[perm[j]][a] * v[j][b] for j in range(12)) / 4
        assert abs(T.det() - 1) < arb("1e-35")
        assert all(
            abs(sum(T[a, b] * v[j][b] for b in range(3)) - v[perm[j]][a]) < arb("1e-35")
            for a in range(3)
            for j in range(12)
        )
        yield 2 * index, T


def arm(v, w, word, opposite):
    U = unit()
    for p in word:
        k = opposite[p]
        U = (
            pulse(v[k], w[k], -2 * arb.pi() / 5)
            * pulse(v[p], w[p], 2 * arb.pi() / 5)
            * U
        )
    chart = U
    assert ORDERS[TRIAL - 25] == (7, 9)
    for p in (7, 9):
        U = pulse(v[p], w[p], arb.pi() / 6) * U
    return U, chart.conjugate().transpose() * U


def forecasts(V, W, marked):
    def reading(m, j, k):
        tr = sum(m[i, i] for i in range(5))
        signal = (
            m[k, k].conjugate() * m[j, k] + m[j, j].conjugate() * m[k, j]
            if marked
            else tr.conjugate() * (m[j, k] + m[k, j])
        )
        return arb(1) / 4 + signal.imag / 50

    return [reading(V, 0, 1), reading(V, 1, 2), reading(W, 0, 2)]


def transfer_probability():
    """Obtain the actual compensated arrival amplitudes from the recorded channel."""
    tape = None
    z = []
    for label in range(1, 6):
        outcome = dynamics.visit(dynamics.launch((label, 0), (0,)), (0, 1, 0))
        (((word, link, report), amplitude),) = [
            (key, amp) for key, amp in outcome.items() if key[0][1] == label
        ]
        assert word == (0, label) and link == (-dynamics.Q[label],)
        if tape is None:
            tape = report
        assert tape == report and abs(abs(amplitude) ** 2 - 0.5) < 1e-14
        z.append(amplitude)
    assert np.ptp(z) == 0
    return np.array(z)


def numbers(out):
    return [round(float(x), 11) for x in out]


def calculate():
    table, words, pin = calibration()
    assert len({tuple(p) for p in words[::2]}) == 60
    named = json.loads((HERE / "archive.json").read_bytes())["levels"][0]["named"]
    central = named["links"][1]
    assert central["pointed_word"] == 30 and central["owners"] == [5008, 5088]
    atomic = (TABLES / "gauge/atomic-rechart.json").read_bytes()
    entries = json.loads(atomic)["port_maps_and_native_word_witnesses"]
    row = entries[15]
    assert row["map"] == words[30].tolist()
    word = min(row["vertex_generator_words"], key=lambda w: (len(w), w))
    C, P = delivery.operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in delivery.probe_blades()])
    route = transfer_probability()
    raw = P @ C[30]
    corrected = C[30].conj().T @ raw
    predicted = np.stack(
        [delivery.detect(x, route, blades) for x in (raw, corrected)], axis=-1
    )
    assert np.max(abs(predicted - table[30] / 2)) < 1e-11
    with ctx.workprec(192):
        v, w = map(frame, oriented_cell_frames())
        opposite = [
            next(
                j
                for j, b in enumerate(v)
                if all(abs(x + y) < arb("1e-35") for x, y in zip(a, b, strict=True))
            )
            for a in v
        ]
        U, held = arm(v, w, word, opposite)
        copied = {}
        pool = {}
        diagonal = {}
        alternatives = {}
        for c, T in turns(v, words):
            V = T.transpose() * U * T
            W = T.transpose() * held * T
            pool[c] = forecasts(V, W, False)
            copied[c] = forecasts(V, W, True)
            assert all(
                p > 0 and p < arb(1) / 2 and p.rad() < arb("1e-35")
                for p in pool[c] + copied[c]
            )
            # Independent full matrix and Born calculation for every hypothesis.
            R = np.eye(5, dtype=complex)
            R[:3, :3] = C[c][:3, :3].real
            pair = R.T @ np.stack((raw[TRIAL], corrected[TRIAL])) @ R

            def check(z, pair=pair):
                out = delivery.detect(pair, z, blades)
                return np.r_[out[0, list(BLADES)], out[1, 6]]

            assert np.max(abs(check(route) - np.array(pool[c], float))) < 1e-11
            assert (
                np.max(
                    abs(
                        sum(check(z) for z in np.diag(route))
                        - np.array(copied[c], float)
                    )
                )
                < 1e-11
            )
            if all(abs(abs(T[k, k]) - 1) < arb("1e-35") for k in range(3)):
                signs = tuple(round(float(T[k, k].real)) for k in range(3))
                diagonal[c] = list(signs)
            else:
                assert all(abs(T[k, k]) < arb("0.8091") for k in range(3))
            alternatives[str(c)] = {
                "turn": words[c].tolist(),
                "joint_plus": numbers(pool[c][:2]),
                "check": numbers(pool[c][2:])[0],
            }
        assert len(diagonal) == 4 and len(pool) == 60
        # Select an interval witness for each of the 1,770 distinct pairs.
        gaps = [
            max(abs(a - b) for a, b in zip(pool[i][:2], pool[j][:2], strict=True))
            for i, j in combinations(pool, 2)
        ]
        assert len(gaps) == 1770 and all(t > arb("0.00178") for t in gaps)
        assert any(t < arb("0.00179") for t in gaps)
        contrast = [
            max(abs(a - b) for a, b in zip(p, q, strict=True))
            for p in pool.values()
            for q in copied.values()
        ]
        assert len(contrast) == 3600 and all(t > arb("0.00183") for t in contrast)
        assert any(t < arb("0.00184") for t in contrast)
        return {
            "prepared_gateway": central,
            "prepared_only": True,
            "arrival": 0.5,
            "chart_word": word,
            "trial": TRIAL,
            "blades": BLADES,
            "order": [7, 9],
            "arm": "raw",
            "instrument_sha256": pin,
            "words_sha256": sha256(atomic).hexdigest(),
            "verified_full_table_entries": predicted.size,
            "diagonal": diagonal,
            "comparisons": len(gaps),
            "max_norm_gap_between": [0.00178, 0.00179],
            "identity": numbers(pool[0][:2]),
            "check": {
                "arm": "corrected",
                "blade": 6,
                "identity": numbers(pool[0][2:])[0],
                "copied_identity": numbers(copied[0]),
                "comparisons": len(contrast),
                "min_three_reading_gap_from_copied_between": [0.00183, 0.00184],
            },
            "alternatives": alternatives,
        }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    text = json.dumps(calculate(), indent=2) + "\n"
    if args.check:
        if text != (HERE / "turns.json").read_text():
            raise SystemExit("Crossing certificate changed")
        print(
            "Confirmed the one-contact preparation, 60 alignments and both blade settings."
        )
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
