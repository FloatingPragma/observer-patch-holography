"""Read the local 13–15 hand while 512–768 exchanges and light arrives."""

import argparse
import json
from pathlib import Path

import numpy as np

from ...measure import require
from ....metric.measure import (
    CLOCKS,
    Detector,
    Modes,
    SOURCE,
    Survey,
    WAIT,
    instrument,
    receipt,
    tours,
    read_angle,
    sample,
)
from ......receipts import matches

HERE = Path(__file__).resolve().parent
GATES = (8, 12, 18)
TIMES = (6, 30)


def histories(m, source, kick, sign, gates):
    """All coherent rays. The integer status is the final source word."""
    status = np.array([0, 1])
    amp = np.array([1, sign], dtype=complex) / np.sqrt(2)
    osc = np.zeros((2, len(source)), dtype=complex)
    currents = {}
    records = []

    def probability():
        v = osc[status == 1]
        a = amp[status == 1]
        h = v.conj() @ v.T
        return np.real(
            a.conj()
            @ (np.exp(h - (np.diag(h).real[:, None] + np.diag(h).real) / 2) @ a)
        )

    rot = np.exp(-1j * m.theta)
    for t in range(TIMES[1] + 1):
        if t in [0, WAIT]:
            pulse = kick if t == 0 else -kick
            amp *= np.exp(-1j * (osc.imag @ pulse))
            osc += pulse
        if t in gates:
            before = probability()
            shift = (1 - 2 * status[:, None]) * source
            moved = 1j * amp * np.exp(-1j * np.sum(shift * osc.imag, axis=1))
            amp = np.r_[amp, moved] / np.sqrt(2)
            osc = np.vstack([osc, osc + shift])
            status = np.r_[status, 1 - status]
            currents[t] = probability() - before
        if t in TIMES:
            records.append((amp.copy(), osc.copy(), status.copy()))
        osc *= rot
    return records, currents


def fringe(record, d):
    amp, osc, word = record
    moved = osc + d
    gram = moved.conj() @ osc.T
    gram -= (
        np.sum(abs(moved) ** 2, axis=1)[:, None] + np.sum(abs(osc) ** 2, axis=1)
    ) / 2
    gram += 1j * (osc.imag @ d)[:, None]
    gram = np.where(word[:, None] == word[None, :], np.exp(gram), 0)
    return amp.conj() @ gram @ amp


def run():
    det = Detector(Survey(4))
    old = json.loads((HERE.parents[2] / "metric/readings.json").read_text())
    require(
        old["run"] == receipt(det.s)
        and tours(det) == old["tour"]
        and old["ldc"] == det.digests,
        "Original setup",
    )
    require([e["mark"] for e in old["events"]] == list(TIMES), "Original marks")
    m = Modes(det)
    x, y, d, j, q = instrument(det, m, SOURCE, (5, 2, 1, 3))
    require(q == 4 and abs(x @ x - y @ y) < 1e-11, "Source")
    tour = m.faces[det.faces[429]] * m.lam / m.factor
    # Two pulse signs, each run at high then low work.
    runs = [histories(m, d, p * tour, s, GATES) for p in [1, -1] for s in [-1, 1]]
    # A signed comparison of face 9 against the unexposed source.
    E = np.zeros((det.ch.S, 4))
    B = np.zeros((det.ch.F, 4))
    mag = []
    for t in range(TIMES[1] + 1):
        mag.append(B[det.faces[9]].copy())
        if t in GATES:
            E[j] += q * np.array([r[t] for _, r in runs])
        det.step.step(E, B)
    mag = np.array(mag)
    contrast = (mag[:, 0] - mag[:, 1] - mag[:, 2] + mag[:, 3]) / 2
    require(max(abs(contrast)) > 1e-4, "Inactive scattering control")
    records = []
    rng = np.random.default_rng(38219)
    for owners, earlier in zip(CLOCKS, old["clocks"]):
        a, b, c, _, _ = instrument(det, m, owners, (5, 4, 1, 2, 3))
        require(max(abs(a @ (x - y)), abs(b @ (x - y))) < 1e-11, "Clock detuning")
        rate = ((a + x) @ (a + x) - (b + x) @ (b + x)) / 108
        arg = np.array(TIMES) * rate
        reference = histories(m, d, tour, 1, ())[0]
        blank = np.array([fringe(r, c) for r in reference])
        pred = earlier["readings"]["even"]["prediction"]
        for i, name in enumerate(["high", "low"]):
            Z = np.array([[fringe(r, c) for r in h] for h, _ in runs[i::2]]).T
            require(max(abs(Z[:, 0] - blank)) < 1e-11, "Source affected clock")
            counts, _ = sample(Z * np.exp(1j * arg[:, None]), rng)
            lo, hi = read_angle(counts)
            require(lo < pred < hi and lo < rate * WAIT < hi, "Time")
            records.append(
                dict(
                    owners=owners,
                    work=name,
                    predicted=pred,
                    counts=counts.tolist(),
                    elapsed=[round(lo - 1e-10, 10), round(hi + 1e-10, 10)],
                )
            )
    return dict(
        run=old["run"],
        slots=GATES,
        arrivals=TIMES,
        four_magnetic_changes=np.rint(mag * 1e12).astype(np.int64).tolist(),
        clocks=records,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = run()
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", data), "Changed receiver data")
        print("Verified three active exchanges and the two material references.")
    else:
        print(json.dumps(data, indent=1))
