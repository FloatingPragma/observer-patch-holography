"""Do private reversals link 27 orthogonal energy probes in one moving code?"""

from argparse import ArgumentParser
from itertools import product
import json
from math import exp, sqrt, asin, cos
from pathlib import Path

import numpy as np

from ...row_04.ordinary_signal import measure as receiver
from ..dressed_scale import study as charges

FILE = Path(__file__).with_name("result.json")
WAITS = [0, 1, 4, 13, 37, 150, 1024]
UNIT = 10**12
EPS = 6e-11
CAP = 96
W1 = 8 * exp(-0.5) - 2


def pp(v):
    return np.rint(UNIT * np.asarray(v)).astype(np.int64).tolist()


def estimate(c, coverage, eps):
    # Projection failure on true channel acting on ideal vectors, then
    # common-environment error on the orthonormal input code.
    d = 4 * eps
    loss = (sqrt(2 * (2 * sqrt(d) + d) / c) + sqrt(27 * d)) ** 2
    angle = 2 * asin(sqrt(1 - coverage)) + asin(sqrt(loss))
    assert angle < np.pi / 2
    return loss, cos(angle) ** 2


def detector(f, source, pair):
    # Independent sharp impulse standards, preserving static parts.
    F = f.field[pair] * f.phase[None, :] ** receiver.SLOTS[:, None]
    M = np.column_stack([np.ones(len(F)), F.real, -F.imag])
    W = np.linalg.inv(M)
    assert np.max(abs(W @ M - np.eye(53))) < 1e-12
    impulse = np.zeros((105, 2))
    impulse[source, [0, 1]] = 3
    flux = np.zeros((27, 2))
    h = []
    for _ in range(max(WAITS) + max(receiver.SLOTS) + 1):
        h.append(impulse[pair].copy())
        flux -= f.c.T @ impulse / 3
        impulse += f.c @ (flux / f.area[:, None]) / 3
    h = np.asarray(h)
    raw = W @ h[receiver.SLOTS]
    amplitudes = (raw[1:27] + 1j * raw[27:]) / 2
    assert np.max(abs(amplitudes - 3 * f.write[:, source])) < 5e-12
    return W, h, raw[0], amplitudes.T


def deficit(delta):
    # Sum of marginal miss rates on the displaced output. First entry for
    # vacuum, remaining entries for each of the one-quantum inputs.
    p = abs(delta) ** 2
    none = -np.expm1(-p)
    return sum(none) + np.r_[0, np.exp(-p) * p * (2 - p)]


def run(mounted=False):
    src = receiver.local.src
    t, c, A, D, _, archive = src.chart(1, mounted)
    f = receiver.local.Field(c.toarray(), A, t.seams, 1)
    prior = json.loads(charges.FILE.read_text())
    assert (
        prior["archive_sha256"] == archive and src.PINS[0] == prior["manifest_sha256"]
    )
    edges = [tuple(v["contact"]) for v in prior["cases"]]
    assert edges == [(5, 21), (14, 32)]
    assert prior["age"] in WAITS
    r = t.seams.index(receiver.local.PAIR)
    i, j = [t.seams.index(x) for x in edges]
    W, curve, steady, (a, b) = detector(f, [i, j], r)
    assert max(abs(curve[:4]).flat) == 0 and abs(curve[4, 1]) > 0.0005
    guard = sum(abs(W[1:]).T).max()
    budget = (25 * 2 + W1) * 1e-12 + 26 * 2 * (CAP + 1) * exp(-CAP / 2)
    assert budget < EPS and guard < 130
    p = abs(b) ** 2
    B = sum(p)
    overlaps = np.exp(-B / 2) * np.r_[1, np.sqrt(p)]
    link = min(overlaps)
    assert link > 0.00121
    projection = np.exp(-B) * (1 - (1 - B) * p)
    assert min(projection) > 0.9578
    # Round the two design constants downward before using the bound.
    loss, held = estimate(0.00121, 0.9578, EPS)
    # Add the component of the reversed vacuum outside the forward code.
    tail = 1 - (1 + B) * exp(-B)
    in_span = projection + exp(-2 * B) * B**2 * p / tail
    reflected = (2 * in_span - 1) ** 2
    relay = sum(overlaps**4) + tail**2
    assert 0.86 < min(reflected) < max(reflected) < 0.90 and relay < 0.94
    # Symmetric added noise ±b preserves all electric means and cancels
    # from the signed mixed comparison of paired work second moments.
    noise_floor = deficit(b)
    assert min(noise_floor) > 0.035
    # Within the affine passive diagonal class, the unknown offset cancels.
    # Bound the complex amplitude seen by the receiver on each line.
    complex_bound = 2 * sqrt(-np.log1p(-4 * EPS)) / abs(b)
    planted = f.k / (9 + f.k)
    hidden = deficit(b * (np.exp(1j * planted) - 1))
    assert max(complex_bound) < 0.026 and min(hidden) > 0.001
    rows = []
    true = 3 * f.write[:, [i, j]].T
    gain = np.sqrt(np.asarray(prior["control_gain"]) / prior["unit"])
    for n in WAITS:
        phase = f.phase**n
        measures = {}
        for name in ["ordinary", "stopped", "late", "changed", "parity"]:
            records = []
            for x, y, i0 in product([0, 1], repeat=3):
                ideal = phase * (x * a + (y - i0) * b)
                packet = x * true[0] + (y - i0) * true[1]
                z = dict(
                    ordinary=phase,
                    stopped=1,
                    late=phase * f.phase,
                    changed=phase * gain,
                    parity=phase * (-1 if x == y == 0 else 1),
                )[name]
                records.append(deficit(packet * z - ideal))
            table = np.array(records).reshape(2, 2, 2, 27)
            if name == "ordinary":
                assert table.max() < 1.0e-20
                measures["largest"] = pp(table.max())
            measures[name] = pp(table.mean((0, 1))[:, [0, 7, 24, 26]])
        # Local trace contrast after removing each orientation's own
        # pre-release baseline. No outcome sorting enters this reading.
        contrast = steady[1] + 2 * (f.field[r] @ (phase * b)).real
        assert abs(contrast - curve[n, 1]) < 1e-11
        rows.append(
            dict(age=n, trace=pp(curve[n]), prediction=pp(contrast), **measures)
        )
    # Hold all joint zero-work probabilities and both proportional response
    # measurements out of the impulse calibration.
    pair = prior["pair"]["native"]
    rate = []
    noise = []
    for sign, key in [(1, "forward"), (-1, "reverse")]:
        u = a + sign * b
        p2 = abs(u) ** 2
        forecast = pp(exp(-sum(p2)) / 4 * np.r_[1, (1 - p2) ** 2])
        assert max(abs(np.asarray(forecast) - pair[key]["zero_and_both"])) <= 6
        rate.append(forecast)
        second = np.array(pair[key]["second"]) / UNIT
        noise.append((second[1:] - second[0]) / (2 * f.nu) ** 2)
    mixed = (noise[0] - noise[1]) / 2
    inferred = mixed / (a.conj() * b).real
    assert max(abs(inferred - 1)) < 1e-6
    # Public-only line controls let a projective relay learn the full word.
    # Making both inputs private forces a common environment by nonzero overlaps.
    return dict(
        release=src.native.RELEASE,
        manifest_sha256=src.PINS[0],
        archive_sha256=archive,
        prior_sha256=src.digest(charges.FILE),
        seed=2026120113,
        unit=UNIT,
        contacts=[list(x) for x in edges],
        receiver=list(receiver.local.PAIR),
        slots=len(W),
        last=int(max(receiver.SLOTS)),
        weight_ceiling=130,
        steady=pp(steady),
        first=4,
        line_samples=[0, 7, 24, 26],
        rows=rows,
        cap=CAP,
        ideal_signs=pp([0.5, 1 / W1]),
        score_ceiling=pp(EPS),
        overlaps=pp(overlaps),
        projection=pp(projection),
        reflected=pp(reflected),
        forward_relay=pp(relay),
        matched_means=pp(noise_floor),
        amplitude_upper=pp(complex_bound),
        hidden_phase=pp(hidden),
        code_loss=pp(loss),
        held_lower=pp(held),
        scaled_noise=pp(inferred),
        rates=rate,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--mounted", action="store_true")
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    report = run(args.mounted)
    if args.write:
        FILE.write_text(json.dumps(report, separators=(",", ":")) + "\n")
    assert json.loads(FILE.read_text()) == report
    print(report["code_loss"], report["held_lower"], report["rows"][3])
