"""The issued Hinge correlation meter on the native Fold actuator."""

from functools import cache
from itertools import product

import numpy as np

from ...fold import frames, instrument as motor, screen as native
from ....executable_model import carrier


CODES = tuple(product(range(12), (-1, 1)))


def mount():
    """Two columns with an oriented first harmonic on the ring about zero."""
    theta = np.arange(5) * (2 * np.pi / 5)
    b = np.zeros((13, 2))
    b[list(frames.R[0])] = np.column_stack([np.cos(theta), np.sin(theta)]) * np.sqrt(
        2 / 5
    )
    b[:12, 0] += 1 / np.sqrt(12)
    b[12, 1] = 1
    return b / np.sqrt(2)


def meter(x):
    return tuple(map(int, np.rint(motor.gain * (x @ x[12]))))


def send(port, sign, frame, hold):
    """Drive in the local frame. Preserve the unrounded pair for transport."""
    chart = [*frame, 12]
    strengths = np.zeros(12)
    strengths[frame.index(port)] = sign
    return motor.act(strengths, mount()[chart], hold)


@cache
def calibration():
    common = frames.ports
    codes = {meter(send(i, s, common, motor.P - motor.phi)): (i, s) for i, s in CODES}
    if len(codes) != len(CODES) or meter(mount()) in codes:
        raise ValueError("Calibration lost resolution")
    return codes


def decode(column, frame):
    """Read just one 13-integer local correlation column."""
    if frame not in frames.turns or len(column) != 13:
        raise ValueError("Invalid chart or meter size")
    aligned = frames.move(column, frame, frames.ports)
    if aligned not in calibration():
        raise ValueError("Uncalibrated correlation word")
    return calibration()[aligned]


@cache
def atlas():
    """Build native addresses independently of the archive."""
    meta, _, charts, _, sides, _ = next(native.screens())
    gateways = {}
    for a, b in carrier.federation(0).external:
        for u, v in ((a, b), (b, a)):
            gateways[u // 12, v // 12] = u % 12
    routes = {}
    for (c, d), i in sides.items():
        j = sides[d, c]
        routes[c, d] = (
            (i, j),
            (gateways[i, j], gateways[j, i]),
            (charts[i, c], charts[j, c]),
        )
    assert len(routes) == len(gateways) == 60
    return meta["native_sha256"], routes


def read(entry):
    """Check both local readings before consulting the stored decoded label."""
    key, authors, ports, turns, columns, label = entry
    pair, gateways, (f, g) = atlas()[1][tuple(key)]
    if (tuple(authors), tuple(ports), tuple(map(tuple, turns))) != (
        pair,
        gateways,
        (f, g),
    ):
        raise ValueError("Entry disagrees with native atlas")
    ((a,), (b,)) = columns
    code = decode(a, f)
    if code != decode(b, g):
        raise ValueError("Authors disagree")
    p, s = code
    sent = send(p, s, f, motor.P - motor.phi)
    received = sent[[f.index(k) for k in g] + [12]]
    if (meter(sent), meter(received)) != (tuple(a), tuple(b)):
        raise ValueError("Pulse replay disagrees")
    if label != [[p, s]]:
        raise ValueError("Wrong published code")
    return *pair, p, s


def certify():
    """Enclose the Hinge detector bins independently of Fold's own bin test."""
    from flint import arb, arb_mat, ctx
    from ....cosmology import PIXEL_AREA

    result = motor.check()
    assert result["dimension"] == 12 and result["centre"] == 1
    assert result["brackets"] == 144 and result["turns"] == 60
    projection = mount() @ mount().T
    slopes = np.array([(d @ projection - projection @ d)[:, 12] for d in motor.D])
    assert np.linalg.matrix_rank(slopes, tol=1e-9) == 8
    with ctx.workprec(160):
        delta = arb(str(PIXEL_AREA)) - (1 + arb(5).sqrt()) / 2
        golden = (1 + arb(5).sqrt()) / 2
        b = arb_mat(13, 2)
        for i in range(12):
            b[i, 0] = 1 / arb(24).sqrt()
        b[12, 1] = 1 / arb(2).sqrt()
        for k, i in enumerate(frames.R[0]):
            angle = 2 * k * arb.pi() / 5
            b[i, 0] += angle.cos() / arb(5).sqrt()
            b[i, 1] = angle.sin() / arb(5).sqrt()
        margin = 500_000_000
        for word, (p, sign) in calibration().items():
            d = arb_mat(motor.A0[p].tolist()) + arb_mat(motor.A1[p].tolist()) * golden
            x = (d * (sign * delta)).exp() * b
            gram = x * x.transpose()
            for k, value in enumerate(word):
                gap = arb(1) / 2 - abs(motor.gain * gram[k, 12] - value)
                assert gap > 0
                margin = min(margin, int((gap * 10**9).lower().floor().unique_fmpz()))
    for f in frames.turns:
        for p, s in CODES:
            assert decode(meter(send(p, s, f, motor.P - motor.phi)), f) == (p, s)
            assert meter(send(p, s, f, 0)) == frames.move(
                meter(mount()), frames.ports, f
            )
    return dict(
        native_sha256=atlas()[0],
        fold=result,
        signed_bins=len(CODES) * 13,
        signed_margin_floor=margin / 10**9,
        slope_rank_at_zero=8,
    )
