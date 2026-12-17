"""Signed switch work on the flagged six-home sky transport."""

import argparse
import json
from fractions import Fraction as F
from itertools import pairwise
from math import pi
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..sky import sky

K = pi / 4
T = F(1, 16)


def sector_ledger():
    db = sky.registration()
    h = sky.HOMES
    sec = sky.s.dynamics.Sector(
        list(pairwise(h)),
        {j: 4 * int(i == 3) for i, j in enumerate(h)},
        [f for _, f in db["edges"]],
    )
    C = sec.launch()
    u = expm(-1j * sec._generator([2]))
    A = u @ u @ C
    assert (
        abs(
            abs(A[sec.words.index(tuple(4 * int(i == h[2]) for i in sec.owners))]) ** 2
            - 1
        )
        < 1e-12
    )
    assert abs(np.vdot(C, u @ u @ A)) ** 2 > 1 - 1e-12

    def energy(x, m):
        w = sec.work(x, m)
        assert abs(w["field"] - 1 / 18) < 1e-12
        assert abs(w["total"] / 6 - np.vdot(x, sec._generator(m) @ x)) < 1e-12
        return w["exchange"] / (6 * K)

    out = {}
    for name, boundary in [("parked", []), ("BA_load", [1])]:
        for leg, (start, end) in enumerate(((C, A), (A, C))):
            reads = [
                energy(start, boundary),
                energy(start, [2]),
                energy(u @ start, [2]),
                energy(end, [2]),
                energy(end, boundary),
            ]
            expected = [
                int(leg == 1 and bool(boundary)),
                1,
                1,
                1,
                int(leg == 0 and bool(boundary)),
            ]
            assert abs(np.array(reads) - expected).max() < 1e-12
            signed = [expected[1] - expected[0], expected[4] - expected[3]]
            probe = expm(-1j * sec._generator(boundary)) @ end
            b = sum(
                abs(z) ** 2
                for w, z in zip(sec.words, probe, strict=True)
                if w[sec.owners.index(h[1])] == 4
            )
            assert abs(b - expected[-1] / 2) < 1e-12
            out[name + ("_reverse" if leg else "_forward")] = {
                "means_k": expected,
                "signed_k": signed,
                "net_k": sum(signed),
                "extra_B": float(b),
            }
    return out


def observed_signs():
    # Calibrate the swap sign on separate copies using the native four-seat
    # X analyzer. For BA with the neutral at C both BA seats are vacant.
    orders = []
    for n in range(5):
        v = sky.product((2,) * n)[:, 3]
        row = []
        for contact in (2, 1):
            if contact == 1 and n % 2:
                # No BA quench midway through a coherent AC transfer.
                continue
            if contact == 1 and abs(v[3]) > 0.99:
                row.append(0)
                continue
            assert abs(v[contact + 2 :]).max() < 1e-12
            word, plus, minus = sky.analysis(contact, "X")
            output = abs(sky.product(word) @ v) ** 2
            assert (
                abs(output[plus].sum() - 0.5) + abs(output[minus].sum() - 0.5) < 1e-12
            )
            row.append(1)
        orders.append(row)
    return orders


def finite_bank():
    # Supplied switch with basis (off/on, empty/full) and two AC rails.
    # A full battery has energy 2k. Work is positive into the AC contact.
    I = np.eye(2)
    X = np.array([[0, 1], [1, 0]])
    sym = (I + X) / 2
    dark = (I - X) / 2
    levels = np.diag([0, 1, 0, 1])
    on = np.diag([0, 0, 1, 1])
    H = 2 * K * (np.kron(I, levels) + np.kron(dark, on))
    # Permute only the occupied total-energy shell, trivially elsewhere.
    switch = np.kron(sym, np.eye(4)[[0, 3, 2, 1]]) + np.kron(
        dark, np.eye(4)[[0, 2, 1, 3]]
    )
    step = expm(-2j * K * np.kron(dark, on))
    for gate in (switch, step):
        assert abs(gate.conj().T @ gate - np.eye(8)).max() < 1e-12
        assert abs(gate @ H - H @ gate).max() < 1e-12
    initial = np.kron(I[:, 1], np.eye(4)[:, 1])
    started = switch @ initial
    assert abs(np.vdot(started, np.kron(I, levels) @ started) - 0.5) < 1e-12
    # Remove the common electric phase only.
    native = sky.product((2, 2))
    assert abs(native[2:4, 2:4] / native[0, 0] - X).max() < 1e-12

    def read(parts):
        final = [switch @ p for p in parts]
        assert (
            abs(
                sum(np.vdot(x[np.array([1, 5])], x[np.array([1, 5])]) for x in final)
                - 1
            )
            < 1e-12
        )
        return sum(abs(v[1]) ** 2 for v in final)

    unmarked = read([step @ step @ started])
    mark = np.kron(I, levels)
    marked = read([step @ step @ v for v in (mark @ started, started - mark @ started)])
    free = read([expm(-2j * H) @ started])
    assert abs(unmarked - 1) + abs(marked - 0.5) + abs(free) < 1e-12
    return {
        "loan_levels_k": [0, 2],
        "mean_loan_k": 1,
        "ending_bank_full": True,
        "A_given_flag": {"controlled": 1, "loan_recorded": 0.5, "autonomous": 0},
    }


def prefix(s):
    # s is the prefix of a frozen exchangeable list of tags to transfer.
    assert 0 <= s <= 1
    moved = T * s
    return {
        "s": str(s),
        "r": str(F(3, 4) + 2 * moved),
        "r_marked": str(F(3, 4) + moved),
        "r_autonomous": "3/4",
        "signed_per_AC_k": [str(moved), str(-moved)],
        "increment_k": {"parked": "1", "BA_load": str(1 - moved)},
        "extra_B_slope": {"parked": "0", "BA_load": str(-moved / 2)},
    }


def run():
    db = sky.registration()
    return {
        **{k: db[k] for k in ("manifest", "extract", "homes")},
        "registered": sector_ledger(),
        "exchange_k_from_fresh_sign_readers": observed_signs(),
        "supplied_bank": finite_bank(),
        "prefixes": [prefix(F(i, 4)) for i in range(5)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = run()
    if parser.parse_args().write:
        Path(__file__).with_suffix(".json").write_text(
            json.dumps(data, indent=2) + "\n"
        )
    print(data)
