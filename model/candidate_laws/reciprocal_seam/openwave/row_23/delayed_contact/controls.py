"""Supplementary calibration, changed dark phase, and matching direct source controls."""

import argparse
import json
from pathlib import Path

import numpy as np

from acquire import HERE, PAIR, DIV, counts, measure, advance

HORIZON = 270


def probe(inst):
    """Set the delayed reference from signed one-source shots and isolated contrasts."""
    f = inst.f
    times = np.arange(HORIZON)
    pulses = f.classical(inst.kicks, HORIZON, watch=inst.seams)[0]
    phases = []
    for i in range(3):
        c, v = advance(inst, i, 1, np.array(0), np.array([1]), times)
        z = (c * np.exp(-np.sum(abs(v) ** 2, axis=-1) / 2)).conjugate()
        phases.append([measure.detector(a) for a in z])
    return dict(
        divisions=DIV,
        isolated=phases,
        single_source=counts(pulses),
        transfers_sha256=measure.sha(HERE / "transfers.json"),
    )


def check_completion():
    """An arbitrary dark phase cancels for a matched split, inverse and final contact."""
    pair = np.array([0, 1, 1]) / np.sqrt(2)
    dark = np.array([0, 1, -1]) / np.sqrt(2)
    blank = np.array([1, 0, 0])
    table = []
    for phase in [1, -1, 1j, -1j, np.exp(1j * np.pi / 3)]:
        contact = (
            np.outer(blank, pair) + np.outer(pair, blank) + phase * np.outer(dark, dark)
        )
        inverse = contact.conj().T
        assert np.max(abs(inverse @ contact - np.eye(3))) < 1e-14
        amplitudes = np.zeros((3, 4), complex)
        for u in range(3):
            for w in range(3):
                amplitudes[w, 2 * (u == 2) + (w == 2)] += inverse[w, u] * contact[u, 1]
        for gate in [np.eye(3), contact]:
            rows = gate @ amplitudes
            # The unshifted words have equal future evolutions and can be summed.
            terms = (rows[:2].conj().T @ rows[:2], np.outer(rows[2].conj(), rows[2]))
            table.append(np.array(terms))
    assert np.max(abs(np.array(table).reshape(5, 2, 2, 4, 4) - table[:2])) < 1e-14


def check_direct(inst):
    """Omit the intervening pair completely, compare the same two remote charges."""
    # The matrix element of the shifted B component in the unshifted one
    # gives its contrast. The first charge is retained throughout.
    from transfer import interval

    t = np.arange(256)[:, None]
    for b in (1, 2):
        for a in (0, 1):
            state = np.zeros((1, 3))
            state[0, 0] = a
            c, v = interval(inst, 1, 0, state, t)
            u, x = interval(inst, c, v, state, 11)
            state[0, b] = 1
            w, y = interval(inst, c, v, state, 11)
            actual = np.array(
                [inst.inner((u[n, 0], x[n, 0]), (w[n, 0], y[n, 0])) for n in range(256)]
            )
            E = inst.f.classical(inst.kicks[:, 0], 267, watch=[inst.seams[b]])[0][:, 0]
            phase = np.convolve(E, np.ones(11), mode="valid")[:256] / 18
            expected = inst.isolated(b, 11).conjugate() * np.exp(-1j * a * phase)
            assert np.max(abs(actual - expected)) < 1e-12


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc", type=Path, default=measure.LDC)
    parser.add_argument("--manifest", type=Path, default=measure.MANIFEST)
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    f, pairs, source = measure.preparation(
        opt.ldc.resolve(), None if opt.archive_only else opt.manifest
    )
    inst = measure.Instrument(f, pairs)
    check_completion()
    check_direct(inst)
    observed = probe(inst)
    earlier = json.loads((PAIR / "readings.json").read_text())
    pulse = earlier["one_source_field_by_tick_receiver_source"]
    assert observed["single_source"][: len(pulse)] == pulse
    assert [v[1] for v in observed["isolated"]] == earlier["first_tick_isolated"]
    dest = HERE / "controls.json"
    if opt.write:
        with dest.open("x") as out:
            json.dump(observed, out, separators=(",", ":"))
            out.write("\n")
    elif observed != json.loads(dest.read_text()):
        raise SystemExit("Calibration records differ")
    print(
        "Matched one-source calibrations, direct charge comparisons and five completions."
    )
