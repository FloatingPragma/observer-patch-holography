"""Compare bright sector counts on two detectors, then send new dwell reports."""

import argparse
import json
import math
from pathlib import Path
import sys
import runpy

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
PARTICLES = HERE.parents[2]
ENERGY = PARTICLES / "energy"
LAW = PARTICLES.parents[1]
dwell = runpy.run_path(str(ENERGY / "dwell/read.py"))
chamber = dwell["chamber"]
sys.path.insert(0, str(ENERGY))
from meter import original_radial  # noqa: E402

sys.path.insert(0, str(LAW / "experiments/outer_binding"))
from carrier import capture  # noqa: E402

GAIN = chamber.GAIN
SHORT = np.array([chamber.T, chamber.T / 2])


def operator(diagonal, link):
    off = np.full(len(diagonal) - 1, link)
    return diags([off, diagonal, off], [-1, 0, 1], format="csr")


def survival(diagonal, link, state, delay):
    evolved = expm_multiply((-1j * delay) * operator(diagonal, link), state)
    return np.vdot(state, evolved)


def settings(ground):
    h = math.pi / 2
    a = math.pi / 4 - 2 * ground
    f = a / h
    return {
        "one": [(0, 1)],
        "two": [(a - h, f), (a, 1 - f)],
        "three": [(-h, 0.2), (0, 0.6), (h, 0.2)],
        "four": [(a - h, 0.75 * f), (a, 0.75 * (1 - f)), (-h, 0.125), (h, 0.125)],
        "fourFullTurns": [
            (-2 * math.pi, 0.012),
            (0, 0.980),
            (2 * math.pi, 0.004),
            (4 * math.pi, 0.004),
        ],
    }


def amplitudes(offsets, delays):
    return sum(w * np.exp(-1j * s * delays) for s, w in offsets)


def words(arm):
    ada, bea = [chamber.decode(arm["books"][name]) for name in ("Ada", "Bea")]
    assert ada == bea
    return np.asarray(ada)


def compare(raw, acquired):
    return {
        "count": len(raw),
        "mismatches": np.flatnonzero(np.rint(raw) != acquired).tolist(),
        "smallestMargin": round(float(np.min(0.5 - np.abs(raw - acquired))), 7),
    }


def run():
    recoil = dwell["opening"]()
    radii, diagonal, link = original_radial(1)
    _, sdiag, _ = original_radial(0)
    energies, modes = eigh_tridiagonal(
        diagonal, np.full(len(diagonal) - 1, link), select="i", select_range=(0, 0)
    )
    ground = float(energies[0])
    state = modes[:, 0]
    raw = []
    for setting in recoil["settings"]:
        kind, num = setting.split("/")
        q = int(num)
        if kind == "bound":
            d = diagonal
            vector = state * np.exp(1j * q * radii)
        else:
            d = sdiag
            vector = np.zeros(len(radii), dtype=complex)
            if kind == "pair":
                vector[31:33] = 1 / np.sqrt(2)
                vector *= np.exp(1j * q * radii)
            else:
                assert kind == "site"
                vector[q - 1] = 1
        raw.append([survival(d, link, vector, t) for t in SHORT])
    values = np.array(raw)
    window = json.loads((ENERGY / "dwell/dwell-books.json").read_bytes())["exposures"][
        "one"
    ]
    (old_long,) = words(window["acquisition"])
    closure = json.loads((LAW / "experiments/energy_closure/books.json").read_bytes())
    trial = {}
    half_dwell = {}
    for name, offsets in settings(ground).items():
        assert abs(sum(w * s for s, w in offsets)) < 1e-12
        assert abs(sum(w for _, w in offsets) - 1) < 1e-12
        minimum = 0.004 if name == "fourFullTurns" else 0.125
        assert all(
            w >= minimum and max(abs(diagonal + s)) + 2 * abs(link) < 1024
            for s, w in offsets
        )
        factor = amplitudes(offsets, SHORT)
        first = compare((-GAIN * (values * factor).imag).ravel(), words(recoil))
        assert not first["mismatches"]
        closure_tests = {}
        for prep in closure:
            wave = state.copy()
            if prep == "alternating":
                wave[1::2] *= -1
            matrix = operator(diagonal + (3 if prep == "shifted +3" else 0), link)
            column = wave[:, None] * np.exp(
                1j * radii[:, None] * np.array([0, 8, -8, 64, -64])
            )
            short = np.array(
                [
                    np.sum(
                        column.conj() * expm_multiply(-1j * dt * matrix, column), axis=0
                    )
                    for dt in SHORT
                ]
            ).T
            energy = (-GAIN * (short * factor).imag).ravel()
            held = [expm_multiply(-1j * dt * matrix, column[:, 1:]) for dt in SHORT / 2]
            # Each sector acquires a global phase, cancelling in every spatial population.
            populations = [
                GAIN * np.sum(abs(shifted[cut:, i]) ** 2)
                for cut in (32, 64)
                for i in range(4)
                for shifted in held
            ]
            closure_tests[prep] = compare(
                np.r_[energy, populations], words(closure[prep])
            )
        assert not any(test["mismatches"] for test in closure_tests.values())
        old_amplitude = np.exp(-1j * ground * 4) * amplitudes(offsets, 4)
        assert int(np.rint(-GAIN * old_amplitude.imag)) == old_long
        prediction = int(
            np.rint(-GAIN * (np.exp(-1j * ground) * amplitudes(offsets, 1)).imag)
        )
        new_signal = sum(
            -GAIN * w * survival(diagonal + s, link, state, 1).imag for s, w in offsets
        )
        assert prediction == int(np.rint(new_signal))
        exposure = capture(202, [prediction], recoil["books"])
        assert words(exposure).tolist() == [prediction]
        trial[name] = dict(
            offsets=[list(pair) for pair in offsets],
            recoil=first,
            closure=closure_tests,
            previousLong=int(old_long),
            orthogonalPrevious=float(old_amplitude.real),
            oneUnit=prediction,
            acquisition=exposure,
        )
        if name in ("one", "fourFullTurns"):
            new_half = sum(
                -GAIN * w * survival(diagonal + s, link, state, 0.5).imag
                for s, w in offsets
            )
            word = int(np.rint(new_half))
            half_dwell[name] = capture(202, [word], recoil["books"])
            expected = {"one": -507636, "fourFullTurns": -491392}
            assert words(half_dwell[name]).tolist() == [expected[name]]
    blank = capture(202, [0], recoil["books"])
    assert words(blank).tolist() == [0]
    assert [r["oneUnit"] for r in trial.values()] == [
        -1013412,
        -1099262,
        -608047,
        -824447,
        -1013412,
    ]
    return dict(ground=ground, trials=trial, halfDwell=half_dwell, disconnected=blank)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "books.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads(path.read_text())
    for label, row in result["trials"].items():
        print(label, row["oneUnit"], row["closure"], flush=True)
