"""One powered hidden delivery, a closed incidence boundary and a finite phase average."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial
from pathlib import Path
from sympy import eye
from ..modular import read as one

HERE = Path(__file__).resolve().parent
ORDER = 126
TICKETS = 2**64


def polynomial(m=ORDER):
    # a[k] = 9^k cos(2 k theta), cos(2 theta) = -1/9.
    a = [1, -1]
    p = [1]
    for k in range(1, m + 1):
        if k > 1:
            a.append(-2 * a[-1] - 81 * a[-2])
        q = [0] * (len(p) + 2)
        for j, b in enumerate(p):
            q[j] += 9**k * b
            q[j + 1] -= 2 * a[k] * b
            q[j + 2] += 9**k * b
        p = q
    return p


def waits():
    p = polynomial()
    Z = sum(p)
    assert len(p) == 253 and p == p[::-1] and min(p) * 16000 > Z > 0
    # A uniform 64-bit word selects one waiting time on each repetition.
    counts = [TICKETS * a // Z for a in p]
    for j in sorted(range(len(p)), key=lambda i: -(TICKETS * p[i] % Z))[
        : TICKETS - sum(counts)
    ]:
        counts[j] += 1
    assert sum(counts) == TICKETS
    assert max(abs(n * Z - TICKETS * a) for n, a in zip(counts, p, strict=True)) < Z
    return counts


def tail():
    # Sum of off-diagonal occupation bands from difference 254 onward.
    a = Q(192, 1000)
    x = 2 * a
    second = sum(x ** (2 * k) / factorial(2 * k) for k in range(7))
    assert second + x**14 / factorial(14) / (1 - x * x / (15 * 16)) < Q("1.07464")
    assert sum(x**j / factorial(j) for j in range(8)) * Q(".682") > 1
    assert one.W**2 < 5 * 323**2
    b = 254 * a - 323 * Q(".07464")
    assert b > 0
    exp_lower = sum(b**j / factorial(j) for j in range(70))
    tv = 1 / (exp_lower * (1 - Q(".682"))) + Q(253, 2 * TICKETS)
    assert tv < Q(63, 10**12)
    return dict(
        phase_trace_distance_below="6.3e-11",
        one_step_below="1.26e-10",
        impulse_per_clock_interval_below="3.78e-10 times moment diameter",
    )


def aperture():
    p, C, A = one.pump.chart()
    u = eye(C.cols)[:, 0] - eye(C.cols)[:, 1]
    d = C * u
    assert C.T * d == 6 * u and A * u == u
    live = {j for j, b in enumerate(d) if b}
    faces = {f for j in live for f in range(C.cols) if C[j, f]}
    assert faces == set(range(4)) and len(live) == 12
    # The only exit incidences are from two dark faces to dark seams.
    rim = [
        (f, j)
        for f in sorted(faces)
        for j in range(C.rows)
        if C[j, f] and j not in live
    ]
    assert all(not u[f] and not d[j] for f, j in rim)
    assert len(rim) == 56 and len({j for f, j in rim}) == 52
    assert all((C.T * d)[f] == 0 for f, j in rim)
    assert all(p["left"][j] >= 0 and p["right"][j] >= 0 for f, j in rim)
    # The extra two faces are necessary when arbitrary measurements of
    # either endpoint are allowed. A one-rim launch reaches the boundary.
    leaks = [Q(-(C[:, f].dot(C[:, 0])), 3 * A[f, f]) for f in (2, 3)]
    assert leaks == [Q(5, 57), Q(1, 3)]
    return dict(
        inside_faces=p["ids"][:4],
        inside_seams=sorted(live),
        exit_incidences=len(rim),
        exit_seams=sorted({j for f, j in rim}),
        wrong_launch_first_magnetic_B=list(map(str, leaks)),
    )


def control():
    # X is the calibrated electric sum divided by twelve. Compare
    # fourth moments at two successive counts with no extra random wait.
    shifts = list(one.pump.MIX)
    rows = []
    for wait in range(2):
        vals = [(Q(m, 3) + n, -2 * m, Q(w)) for m, n, w in shifts]
        if wait:
            vals = [(x + (y - 2 * x) / 3, y - 2 * x, w) for x, y, w in vals]
        rows.append([sum(w * x**j for x, y, w in vals) for j in (2, 4)])
    assert rows[0][0] == rows[1][0] == Q(6498, 5)
    assert rows[0][1] != rows[1][1]
    return dict(
        unaveraged_fourth_difference=str(rows[1][1] - rows[0][1]),
        outside_blind_but_inside_square=str(rows[0][0]),
    )


def run(full=False):
    raw = (one.HERE / "readings.json").read_bytes()
    report = json.loads(raw)
    assert report == one.run(full)
    return dict(
        release=report["release"],
        run=report["run"],
        manifest_sha256=report["manifest_sha256"],
        one_sha256=sha256(raw).hexdigest(),
        aperture=aperture(),
        control=control(),
        bound=tail(),
        selector_counts=[str(n) for n in waits()],
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    opts = parser.parse_args()
    data = run(opts.full)
    if opts.verify:
        assert data == json.loads((HERE / "readings.json").read_text())
        print("Checked the 56 exits, the wait selector and the stationarity bound.")
    else:
        print(json.dumps(data, indent=2))
