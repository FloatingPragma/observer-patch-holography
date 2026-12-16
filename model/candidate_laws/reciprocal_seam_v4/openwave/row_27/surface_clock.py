"""Two local clocks, three service phases and four disjoint electric apertures."""

from itertools import combinations, product
import json
from math import sqrt
from pathlib import Path

import numpy as np

from . import face_order as f

OUT = Path(__file__).with_suffix(".json")
HORIZON = 8
NAMES = "ABCD"
ALTERNATE = (3727, 3724)


def transfer(ports):
    """Direct free electric impulse response, one column per signed sender."""
    _, chart, c, labels, bank = f.apparatus()
    p = bank[[labels.index(x) for x in ports]].T.toarray().astype(float)
    assert np.max(abs(p).sum(axis=1)) == 1
    e = np.zeros((len(chart.seams), 4))
    rows = [chart.index[tuple(sorted(x))] for x in ports]
    orient = np.array([1 if i < j else -1 for i, j in ports])
    area = np.array(chart.areas, float)
    tape = []
    for _ in range(HORIZON):
        p -= (c.T @ e) / 3
        e += c @ (p / (3 * area[:, None]))
        tape.append((orient[:, None] * e[rows]).T)
    return np.stack(tape)


def scan(tape, home, mirrors):
    """Repeat all service phases and signs. Flush buffered samples on service."""
    phases = list(product(range(3), repeat=len(mirrors)))
    signs = list(product((-1, 1), repeat=len(mirrors)))
    clock, gain = (np.array(x) for x in zip(*product(phases, signs), strict=True))
    kicks = np.zeros((HORIZON + 1, len(clock), 4))
    kicks[0, :, home] = 1
    buffer = np.zeros_like(gain, dtype=float)
    readings = []
    for t in range(1, HORIZON + 1):
        y = sum(kicks[j] @ tape[t - 1 - j] for j in range(t))
        buffer += y[:, mirrors]
        now = t % 3 == clock
        kicks[t, :, mirrors] = (now * buffer * gain).T
        buffer[now] = 0
        signed = y[:, home] * gain.prod(axis=1)
        readings.append(signed.reshape(len(phases), len(signs)).mean(axis=1))
    series = np.array(readings)
    total = series.sum(axis=1)
    first = int(np.flatnonzero(abs(total) > 1e-7)[0])
    return dict(
        onset=first + 1,
        coefficient=round(float(total[first]), 14),
        phases=[phases[k] for k in np.flatnonzero(abs(series[first]) > 5e-8)],
    )


def infer(records):
    """A and B each infer the other triangle, then compare one shared leg."""

    def leg(i, j, k):
        return (
            records[i][j + k]["onset"]
            - (records[i][j]["onset"] + records[i][k]["onset"]) / 2
        )

    cd = leg("A", "C", "D")
    ratio = cd / leg("B", "C", "D")
    ac, ad = ratio * leg("B", "A", "C"), ratio * leg("B", "A", "D")
    bc, bd = leg("A", "B", "C"), leg("A", "B", "D")
    a = {j: (records["A"][j]["onset"] / 2) for j in "BCD"}
    b = {j: (ratio * records["B"][j]["onset"] / 2) for j in "ACD"}
    assert a["C"] - ac == a["D"] - ad and b["C"] - bc == b["D"] - bd
    ab = a["B"] - a["C"] + ac
    assert ab == b["A"] - b["C"] + bc
    return dict(
        rate_B=ratio,
        lag_A=2 * (a["C"] - ac),
        lag_B=2 * (b["C"] - bc),
        legs=dict(AB=ab, AC=ac, AD=ad, BC=bc, BD=bd, CD=cd),
    )


def panel(ports):
    tape = transfer(ports)
    reports = {}
    for i in (0, 1):
        other = [j for j in range(4) if j != i]
        reports[NAMES[i]] = {
            "".join(NAMES[j] for j in pair): scan(tape, i, pair)
            for n in (1, 2)
            for pair in combinations(other, n)
        }
    return dict(ports=ports, records=reports, solution=infer(reports))


def report():
    reg = f.apparatus()[0]
    r = (4 * sqrt(378) - 28) / 47
    return dict(
        release=reg["release"],
        level=reg["level"],
        seed=reg["seed"],
        archive=reg["archive_sha256"],
        manifest=reg["manifest_sha256"],
        scope="Held field and supplied three-phase mirror. Delays in A writes.",
        primary=panel(f.PORTS),
        changed=panel((*f.PORTS[:-1], ALTERNATE)),
        one_home_plane=dict(AB=r, lag_A=4 - 2 * r),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=2))
