"""Electric histories at a single seam. Calibration and count inversion use local data only."""

import argparse
import json
from math import ceil, exp, log, sqrt
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from scipy.special import hyp1f1
import networkx as nx

from ..equal_visit import acquire as src
from ..quantum_flight.launch import Field
from ...row_13.radiation_exchange import spectrum

HERE = Path(__file__).resolve().parent
PAIR = (52, 56)
# Rank-revealing pilot from the vacuum response only, frozen across all signals.
SLOTS = np.array(
    [
        0,
        28,
        43,
        56,
        58,
        90,
        99,
        108,
        123,
        148,
        179,
        199,
        201,
        264,
        285,
        304,
        323,
        337,
        381,
        392,
        426,
        433,
        459,
        468,
        493,
        514,
        554,
        583,
        593,
        600,
        607,
        625,
        634,
        654,
        693,
        718,
        751,
        772,
        794,
        824,
        826,
        841,
        878,
        887,
        930,
        942,
        952,
        968,
        981,
        986,
        1017,
        1019,
    ]
)
CAP = 40
ERR = 0.0002
TOL = 1e-12
CAL = 0.00016
W1 = 8 * exp(-0.5) - 2
W0 = 2


def calibration(g, j, cross, h):
    """Return two coefficient vectors and a whitened complementary frame.

    h is the contrast between two sharp returns at age zero.
    cross is the vacuum covariance at the detection age against age zero.
    """
    root = np.linalg.cholesky(g)
    w = np.linalg.inv(root)

    def unit(x):
        return x / np.linalg.norm(x)

    x = unit((w @ cross @ w.T) @ (w @ h))
    y = unit(-(w @ j @ w.T) @ x)
    assert abs(x @ y) < 1e-9
    out = np.linalg.qr(np.stack([x, y], axis=1), mode="complete")[0][:, 2:]
    return w.T @ np.column_stack((x, y, out))


def setting(frame, rng, packet):
    """One coupled sign read. A draw above the cap scores a fair coin."""
    if packet:
        # Choose y with density exp(-y/2)|1-y|/W1 by rejection
        # from (1+y)exp(-y/2)/6.
        while True:
            y = rng.gamma(1 if rng.random() < 1 / 3 else 2, 2.0)
            if rng.random() * (1 + y) <= abs(1 - y):
                break
        angle = rng.uniform(0, 2 * np.pi)
        v = frame[:, :2] @ [np.cos(angle), np.sin(angle)]
        sign = 1 if y <= 1 else -1
    else:
        y = rng.exponential(2.0)
        u = rng.normal(size=50)
        v = frame[:, 2:] @ (u / np.linalg.norm(u))
        sign = 1
    if y > CAP:
        return None, 0
    return sqrt(y) * v, sign


def bounds(target_sign, outside_sign, err=ERR + CAL):
    # Sign expectations. Truncation and numerical allowances are separate.
    loss1 = 2 * (CAP + 1) * exp(-CAP / 2) + 1e-8
    loss0 = 2 * exp(-CAP / 2) + 1e-8
    lo = (target_sign - err) * W1 - loss1
    hi = (target_sign + err) * W1 + loss1
    outside = 25 * max(0.0, 1 - (outside_sign - err) * W0 + loss0)
    return max(0, lo - outside), min(1, hi)


def pulse_bank(f, e):
    # Vacuum sign contrasts and deterministic kick responses at positive lags.
    # v[t] = <E(t)E(0)> in vacuum.
    length = int(SLOTS[-1]) + max(src.WAITS) + 1
    v = f.phase[None, :] ** np.arange(length)[:, None] @ (f.field[e] ** 2)
    base = np.exp(-v[0].real / 32)
    pair = np.exp(-(v[0].real + v.real) / 16)
    shifted = v.imag / 2  # mean after exp(-i E(0)/4)
    return base, pair, shifted


def decode(base, pair, shifted):
    g = -16 * np.log(pair) + 32 * np.log(base)
    j = 2 * shifted
    t = SLOTS[:, None] - SLOTS
    # Round the measured local moments. No field vectors enter calibration().
    G = g[abs(t)].round(13)
    J = (np.sign(t) * j[abs(t)]).round(13)
    cross = {n: g[abs(t + n)].round(13) for n in src.WAITS}
    return G, J, cross


def marginal(a, b, f, marked=False):
    """One quantum in f, with no restriction elsewhere, on a selected copy."""
    x, y = np.vdot(f, a), np.vdot(f, b)
    diag = (
        abs(x) ** 2 * np.exp(-(abs(x) ** 2)) + abs(y) ** 2 * np.exp(-(abs(y) ** 2))
    ) / 2
    if marked:
        return diag
    t = np.vdot(a, b) - np.vdot(a, a).real
    z = x.conjugate() * y
    return (diag - (z * np.exp(t - z)).real) / (-np.expm1(t).real)


def arms(field, pair):
    k = field.edges.index(pair)
    b = 3 * (field.phase - 1) * field.write[:, k]
    return field.phase * b, b


def sharp(field, pair, e):
    """Two separately booked histories in real seam units, without modal data."""
    edge = field.edges.index(pair)
    E = np.zeros((len(field.edges), 2))
    flux = np.zeros((len(field.area), 2))

    def step():
        flux[:] -= (field.c.T @ E) / 3
        E[:] += field.c @ (flux / field.area[:, None]) / 3

    for arm in range(2):
        E[edge, arm] += 3
        step()
        E[edge, arm] -= 3
    trace = []
    for _ in range(SLOTS[-1] + max(src.WAITS) + 1):
        trace.append(E[e, 0] - E[e, 1])
        step()
    return np.array(trace)


def first_read(field, pair, e):
    # Exact first change, with neither modal projection nor a tolerance.
    E = np.zeros((len(field.edges), 2), dtype=object)
    flux = np.zeros((len(field.area), 2), dtype=object)
    c = field.c.astype(int)
    area = np.array([F(round(x * 6), 6) for x in field.area], dtype=object)

    def step():
        flux[:] -= F(1, 3) * (c.T @ E)
        E[:] += F(1, 3) * (c @ (flux / area[:, None]))

    for arm in range(2):
        E[field.edges.index(pair), arm] += 3
        step()
        E[field.edges.index(pair), arm] -= 3
    for n in range(52):
        if E[e, 0] != E[e, 1]:
            return [n, str(E[e, 0] - E[e, 1])]
        step()
    raise ValueError("blind")


def measurements(field, pair, n, others, receiver, G, J, C, trace):
    a, b = arms(field, pair)
    h = trace[SLOTS].round(13)
    rot = field.phase**n
    frame = calibration(G, J, C[n], h)
    # Check the predictions against both the withheld sharp mean and the optical model.
    later = trace[SLOTS + n]
    predicted = C[n] @ np.linalg.solve(G, h)
    np.testing.assert_allclose(later, predicted, rtol=0, atol=3e-9)
    effective = receiver.conj().T @ frame
    d = rot * (a - b) / np.linalg.norm(a - b)
    np.testing.assert_allclose(
        effective[:, :2], np.column_stack((d, 1j * d)), rtol=0, atol=1e-8
    )
    np.testing.assert_allclose(
        (effective.conj().T @ effective).real, np.eye(52), rtol=0, atol=1e-8
    )
    # Integrate the two randomized signs exactly in the ideal calibration.
    # The two arms agree everywhere perpendicular to d.
    s = np.vdot(a, a).real
    z = np.vdot(a, b) - s
    den = -np.expm1(z).real
    common = rot * a - d * np.vdot(d, rot * a)
    outside = np.vdot(common, common).real
    m = marginal(rot * a, rot * b, d)
    p0 = hyp1f1(1, 26 - 1, -outside)
    p = np.exp(-s) * (-z.real) / den
    np.testing.assert_allclose(m * np.exp(-outside), p, rtol=0, atol=1e-11)
    lo, hi = bounds(m / W1, p0 / W0)
    assert lo <= p <= hi and lo > 0.94

    def upper(x):
        return bounds(x / W1, 0)[1]

    return dict(
        n=n,
        one_sign=m / W1,
        empty_sign=p0 / W0,
        lower=lo,
        truth=p,
        flag=den / 4,
        missed_wait_upper=upper(marginal(a, b, d)),
        marked_upper=upper(marginal(rot * a, rot * b, d, True)),
        wrong_source_upper=max(
            upper(marginal(rot * aa, rot * bb, d)) for aa, bb in others
        ),
        mean_number=(s - (np.vdot(a, b) * np.exp(z)).real) / den,
        sharp_residual=max(abs(later - predicted)),
    )


def rounded(x):
    return round(float(x), 10)


def run(mounted=False):
    src.check_operations()
    t, c, area, _, strict, sha = src.chart(1, mounted)
    paths = src.HERE / "trials.json"
    trial = json.loads(paths.read_bytes())["charts"][0]
    assert trial["manifest_sha256"] == src.PINS[0] and trial["archive_sha256"] == sha
    assert list(sorted(strict)) == [(1, 3), (10, 11), (25, 66)]
    graph = nx.Graph(t.seams)
    poly, _ = spectrum.polynomial(mounted)
    assert spectrum.certify(poly) == [[2, 25, 25], [52]]
    field = Field(c.toarray(), area, t.seams, 1)
    e = t.seams.index(PAIR)
    assert sum(bool(r.any()) for r in field.c) == 101
    assert not field.field[t.seams.index((12, 16))].any()
    bank = pulse_bank(field, e)
    G, J, C = decode(*bank)
    sigma = sqrt(np.linalg.eigvalsh(G)[0] - 52 * TOL)
    assert sigma > 0.047
    alpha = 52 * TOL / 0.047**2
    assert alpha < 2.5e-8 and (sqrt(10 * CAP) + CAP) * 80 * alpha < CAL
    receiver = field.phase[None, :] ** SLOTS[:, None] * field.field[e]
    rows = []
    for pair in sorted(strict):
        others = [arms(field, x) for x in strict if x != pair]
        trace = sharp(field, pair, e)
        results = [
            measurements(field, pair, n, others, receiver, G, J, C, trace)
            for n in src.WAITS
        ]
        j = field.edges.index(pair)
        a, b = arms(field, pair)
        assert 2 * np.linalg.norm(a - b) > 0.14
        raw = trial["rows"][j]
        assert list(pair) == raw[:2] and raw[2] == 1
        for r in results:
            assert (
                abs(r["truth"] - raw[8] / src.UNIT) < 1e-11
                and abs(r["flag"] - raw[3] / src.UNIT) < 1e-11
            )
            assert r["mean_number"] < 2 and r["sharp_residual"] < 1e-10
        row = results[0]
        for r in results:
            for key in (
                "one_sign",
                "empty_sign",
                "lower",
                "truth",
                "flag",
                "mean_number",
                "marked_upper",
                "wrong_source_upper",
            ):
                assert abs(r[key] - row[key]) < 1e-10
        rows.append(
            dict(
                owners=list(map(int, pair)),
                distance=min(
                    nx.shortest_path_length(graph, a, b) for a in PAIR for b in pair
                ),
                **{
                    k: rounded(row[k])
                    for k in row
                    if k not in ("n", "missed_wait_upper", "sharp_residual")
                },
                missed_wait_upper=[rounded(r["missed_wait_upper"]) for r in results],
                first_sharp_difference=first_read(field, pair, e),
                equivalent_contacts=[
                    list(map(int, x))
                    for x, v in zip(field.edges, field.c)
                    if np.array_equal(v, field.c[j]) or np.array_equal(v, -field.c[j])
                ],
            )
        )
    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=sha,
        trials_sha256=src.digest(paths),
        design_sha256=src.digest(HERE / "DESIGN.md"),
        receiver=list(PAIR),
        slots=SLOTS.tolist(),
        waits=src.WAITS,
        complete_contacts=101,
        blind_bridges=4,
        minimum_gain=round(sigma, 7),
        first_vacuum_sign=rounded(bank[0]),
        calibration_tolerance=TOL,
        radial_limit=CAP,
        sign_tolerance=ERR,
        extra_sign_allowance=CAL,
        per_bank_99=ceil(2 * log(2 * 2 * len(rows) * len(src.WAITS) / 0.01) / ERR**2),
        controls=dict(
            matching_plus_orthogonal=[rounded(1 / W1), 0.48],
            coherent_one_upper=rounded(1 / exp(1)),
        ),
        records=rows,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = run(args.archive)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    assert data == json.loads(path.read_bytes())
    print("Single-contact predictions checked.")
