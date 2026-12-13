"""Two charge placements, one actual visitor and a test of a repeated channel."""

from argparse import ArgumentParser
import json
from math import log, sqrt, floor
from fractions import Fraction as F
from pathlib import Path

import numpy as np

from ....electric import swap_term
from ...check_readings import check
from ..phase_response import study as previous

FILE = Path(__file__).with_name("result.json")
base = previous.prior
U = base.U
pp = base.pp
SEED = 2026121823
N = 2**23
TOL = {
    k: 500
    for k in "visibility mask visitor work observed predicted static_link calibrated gain alternate_gain altered stay lines overlap lower".split()
}


def amplitude(R, n, write, incoming, slope):
    """Chronological displacement, free clock and charge exchange sign."""

    def shifted(x, h):
        return h + x, np.exp(1j * np.imag(np.vdot(h, x)))

    v, p = shifted(write, incoming)
    v, q = shifted(-write, v * R**n)
    u = R**n * incoming
    inner = np.exp(np.vdot(u, v) - np.vdot(u, u) / 2 - np.vdot(v, v) / 2)
    return p * q * inner * np.exp(-1j * n * slope)


def pilots(f, t):
    i, j = t.seams.index((9, 37)), t.seams.index((20, 78))
    assert swap_term(1, 4).flux == -1
    a, b = 3 * f.write[:, i], -swap_term(1, 4).flux * f.write[:, j]
    aa, _, _ = previous.controls(f, t, i)
    bb, _, _ = previous.controls(f, t, j)
    assert max(abs(aa - a)) < 1e-11 and max(abs(bb / 3 - b)) < 1e-11
    _, _, idx, _, bg = base.prepare(t)
    assert idx[5] == j
    return a, b, aa, bb / 3


def count(turn, age, v, link, rng):
    # One report per trial. The charge question uses the input only at readout.
    m = int(rng.binomial(N, min(1.0, (1 + v) / 2)))
    # A fixed preparation mark or an out-of-alignment plate.
    off = int(rng.binomial(N, 0.5))
    # Eight sign banks and eight empty-output tests.
    gap = log(16 / 0.01)
    d = gap / N
    low = 2 * m / N - 1 - sqrt(2 * gap / N)
    bound = (v - low + (1 + v) * d + 2 * sqrt((1 - v * v) * d)) / (2 * v)
    assert bound < 0.0014
    return dict(
        age=age,
        side=turn,
        success=m,
        clicks=0,
        marked=off,
        visibility=pp(v),
        mask=pp(link),
        lower=floor((1 - bound) * U),
    )


def run(mounted=False):
    src = base.src
    t, c, A, D, _, sha = src.chart(1, mounted)
    prev = json.loads(previous.FILE.read_bytes())
    assert src.PINS[0] == prev["manifest_sha256"] and sha == prev["archive_sha256"]
    f = base.prev.Field(c.toarray(), A, t.seams, 1)
    R = f.phase
    E = 2 * f.nu
    a, b, aa, bb = pilots(f, t)
    i, j = t.seams.index((9, 37)), t.seams.index((20, 78))
    # Two direct visitor bills on the release and after a stationary move.
    graph = base.nx.Graph(t.seams)
    meter = base.Meter(graph)
    q = sum(base.unit(z) for z in (6, 11, 78)) - 3 * base.unit(9)
    X, Y = 3 * (base.unit(9) - base.unit(37)), base.unit(20) - base.unit(78)

    def W(x):
        return F(int(x @ meter.exact @ x), 18 * meter.den)

    bills = []
    for h in [q, q + X]:
        signed = F(int((meter.exact[78] - meter.exact[20]) @ h), meter.den)
        bills.append((1 - 2 * signed) / 18)
    interaction = bills[1] - bills[0]
    ds = [W(q + y * Y + X) - W(q + y * Y) for y in [0, 1]]
    assert ds[1] - ds[0] == interaction and str(W(q)) == prev["floor"]
    assert abs(float(interaction) + 2 * E @ (aa.conj() * bb).real) < 1e-12
    g = np.array([float(z) / 6 for z in ds])
    h = float(W(q + Y) - W(q)) / 6
    assert abs(float(W(q + Y) - W(q)) + E @ (abs(b) ** 2) - float(bills[0])) < 1e-13
    # Pulse readings without changing the colour placement.
    zero = np.zeros_like(a)
    lines = np.eye(26) * bb
    blank = amplitude(R, 1, a, zero, g[0])
    angles = np.array([np.angle(amplitude(R, 1, a, x, g[0]) / blank) for x in lines])
    sharp = -(E / 3) * (aa.conj() * bb).real
    assert abs(angles - sharp).max() < 1e-13 and min(abs(sharp)) > 7e-6
    predicted = 6 * sum(angles)
    gain = angles / sharp
    assert abs(predicted - float(interaction)) < 2e-12 and max(abs(gain - 1)) < 1e-10
    low = E - E[0] < float(W(q))
    assert low.sum() == 2
    w = R.imag
    # A different transverse response preserving the static charge term.
    alt = np.where(low, 1.25, 1 - 0.25 * sum(sharp[low]) / sum(sharp[~low]))
    assert abs(sharp @ (alt - 1)) < 1e-13
    tests = []
    for n in [0, 1, 2, 3, 13, 100]:
        direct = amplitude(R, n, a, b, g[1]) / amplitude(R, n, a, zero, g[0])
        pilot = (R**n).imag / w * angles
        forecast = sum(pilot) - n * predicted / 6
        visitor = [
            amplitude(R, n, b, k * a, h + k * float(interaction) / 6) for k in [0, 1]
        ]
        assert abs(visitor[1] / visitor[0] - direct) < 1e-12
        assert abs(np.angle(direct) - forecast) < 1e-11
        tests.append(
            dict(
                age=n,
                observed=pp(np.angle(direct)),
                predicted=pp(forecast),
                altered=pp(alt @ pilot - n * float(interaction) / 6),
                visitor=previous.phases(np.array(visitor)),
            )
        )
    assert abs(tests[2]["observed"] / U + 1 / 135) < 1e-11
    # Frame angles use the measured impulse and the independently calibrated motion.
    d1, d2 = (R - 1) * a, (R**2 - 1) * a
    angle = -2 * np.imag(d1.conj() @ d2)
    K = (f.c / f.area) @ f.c.T
    assert abs(K[i, i] - 2.2) < 1e-12 and abs(K[j, i] + 1.2) < 1e-12
    assert abs(angle - 11 / 270) < 1e-12
    frame = (np.sin(angle / 2)) ** 2 / 24
    assert frame > 1.72e-5
    assert abs(tests[2]["altered"] - tests[2]["observed"]) > 5.6e-5 * U
    # Additional check with coherent commands and the opposite-placement gradient.
    test_command = np.random.default_rng(SEED + 1)
    inputs = (
        test_command.normal(size=(32, 26)) + 1j * test_command.normal(size=(32, 26))
    ) / sqrt(26)
    for n in range(4):
        for alt_g in g:
            for pulse in inputs:
                signal = amplitude(R, n, a, pulse, alt_g)
                model = previous.native_sign(aa, R, alt_g, {}, n)
                phase = 2 * np.vdot(pulse, (1 - R ** (-n)) * aa).imag
                assert abs(signal - model * np.exp(1j * phase)) < 1e-11

    # Coverage at formation and the first three steps.
    rng = np.random.default_rng(SEED)
    bank = []
    for y in (0, 1):
        for n in range(4):
            z = amplitude(R, n, a, zero, g[y])
            z0 = previous.native_sign(aa, R, g[y], {}, n)
            # Two routes to one unit amplitude agree up to rounding of any platform's BLAS.
            assert abs(z - z0) < 1e-12
            bank.append(count(y, n, min(1.0, abs(z)), np.angle(z), rng))
    # A nonlinear alternative acts only on the orthogonal complement
    # of every formation column. All probes at ages zero and one pass.
    x, y = [tuple(k - 1 for k in pair) for pair in prev["held"]]
    C = abs(d1) ** 2
    L, H = x, y
    p = np.exp(-sum(C))
    low_stay = (1 + p * np.prod(C[list(L + H)])) / 2
    high_stay = p * np.prod(1 - C[list(H)]) ** 2 / 2
    assert 0.48 < high_stay < 0.484 and abs(low_stay - 0.5) < 1e-12
    # Phase test from a different programme, with independent real and imaginary signs.
    check_visit = []
    for n in [0, 1]:
        s = amplitude(R, n, b, zero, h)
        assert abs(s - amplitude(R, n, b, a, h + float(interaction) / 6)) < 1e-12
        check_visit.append(pp([s.real, s.imag, abs(s)]))
    return dict(
        release=prev["release"],
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        prior_sha256=src.digest(previous.FILE),
        level=1,
        seed=prev["seed"],
        unit=U,
        contact=[9, 37],
        visitor_contact=[78, 20],
        floor=prev["floor"],
        work=pp(bills),
        gaps=[str(x) for x in ds],
        static=str(interaction),
        static_link=pp(predicted),
        lines=pp(angles),
        calibrated=pp(sharp),
        gain=pp(gain),
        alternate_gain=pp(alt),
        tests=tests,
        certificate={"commutator": "11/270", "frame_pp12": floor(frame * U)},
        draw=SEED,
        attempts=N,
        signs=bank,
        overlap=check_visit,
        held=prev["held"],
        stay=pp([low_stay, high_stay]),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--mounted", action="store_true")
    p.add_argument("--write", action="store_true")
    s = p.parse_args()
    z = run(s.mounted)
    if s.write:
        FILE.write_text(json.dumps(z, indent=2) + "\n")
    check(z, json.loads(FILE.read_bytes()), TOL)
    for k in ["tests", "signs", "overlap", "stay"]:
        print(z[k])
