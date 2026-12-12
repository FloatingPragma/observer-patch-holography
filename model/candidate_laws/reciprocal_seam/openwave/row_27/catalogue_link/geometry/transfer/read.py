"""Three receiving contacts and two reciprocal launches on the clamped A/B arms."""

import argparse
from cmath import phase
from fractions import Fraction as Q
from itertools import combinations
import json
from pathlib import Path

from mpmath import mp
from sympy import Matrix, ones, zeros

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.transfer import (
    read as src,
)

HERE = Path(__file__).resolve().parent
LAUNCH = (0, 2)
TARGET = ((968, 644), (665, 998), (689, 666))
# On terminal copies route the upper at 968 and colour at 998 to opposite
# ends. No route touches its own measured contact.
ROUTES = (
    ((968,), (998, 665, 667, 666, 689, 691, 688, 644)),
    ((968, 644, 688, 691, 689, 666, 667, 665), (998,)),
    ((968, 644, 688, 691, 689), (998, 665, 667, 666)),
)
COUNTS = tuple(range(8))
SCALE = 10**10


def transposition(path):
    edges = list(zip(path, path[1:]))
    return edges + edges[-2::-1]


def send(stocks, ring):
    i, j = next(
        (i, j)
        for i, j in combinations(range(6), 2)
        if abs(src.lead.m.t.swap_term(stocks[ring[i]], stocks[ring[j]]).flux) == 1
    )
    return transposition(ring[i : j + 1]) + transposition(ring[j:] + ring[: i + 1])


def execute(stocks, edges, word):
    state = stocks.copy()
    label = {i: i for i in state}
    impulse = zeros(len(edges), 1)
    for i, j in word:
        t = src.lead.m.t.swap_term(state[i], state[j])
        state[i], state[j] = t.left, t.right
        label[i], label[j] = label[j], label[i]
        impulse[edges.index(tuple(sorted((i, j))))] += t.flux * (1 if i < j else -1)
    return state, label, impulse


def check_operations(start, edges, faces, D, C, rows):
    variants = [start]
    for _, g in rows:
        # Vacancies and upper singles have identical charge for all these
        # exchanges. Preserve the distinguished upper at 968 and track tags.
        st = {
            i: {1: 1, -3: 5, 0: 0}[int(q)]
            for i, q in zip(sorted(start), D * g, strict=True)
        }
        assert st[968] == 0 and st[998] == 1
        st[968] = 4
        variants.append(st)
    for st in variants:
        for i in LAUNCH:
            word = send(st, faces[i])
            assert len(word) == 10
            state, label, y = execute(st, edges, word)
            assert state == st and all(i == j for i, j in label.items())
            assert y in (C[:, i], -C[:, i])
            assert execute(st, edges, word[::-1])[2] == -y
        for (i, j), paths in zip(TARGET, ROUTES, strict=True):
            moves = [e for path in paths for e in zip(path, path[1:])]
            assert all(set(e) != {i, j} for e in moves)
            state, label, _ = execute(st, edges, moves)
            assert (label[i], label[j], state[i], state[j]) == (968, 998, 4, 1)
    return len(variants)


def flight(C):
    E, B = C, zeros(3)
    out = {}
    for n in range(max(COUNTS) + 1):
        if n in COUNTS:
            out[n] = E
        B = B - C.T * E / 3
        E = E + C * B / 3
    return out


def number(x):
    a = Q(x)
    return mp.mpf(a.numerator) / a.denominator


def background(start, D, C, rows, k, idx, sign):
    # Characteristic function of the pre-marker field on this oriented edge.
    lift = D.T * (D * D.T + ones(13)).inv()
    g = lift * Matrix([src.lead.m.t.Q[start[i]] for i in sorted(start)])
    fixed = sum(
        number(abs(w)) * mp.exp(-mp.j * sign * number(f[idx]) / 54)
        for w, f in rows
        if (w > 0) == (k == 4)
    )
    phase0 = mp.exp(-mp.j * sign * number(g[idx]) / 54)
    idle = number(1 - src.LIVE[k] - Q(27, 40))
    assert abs(
        sum(number(abs(w)) for w, _ in rows if (w > 0) == (k == 4))
        + number(src.LIVE[k])
        + idle
        - 1
    ) < mp.mpf("1e-30")
    # c5 transverse variance on any outer contact. The static gradient
    # has already been included in the means above.
    var = 3 / mp.sqrt(4 * (1 - mp.mpf(4) / 36)) + 6 / mp.sqrt(7 * (1 - mp.mpf(7) / 36))
    base = mp.exp(-mp.j / 108 - var / (2 * 54**2))
    t = src.pulse(C, k)[2]
    out = {}
    for n in range(max(COUNTS) + 1):
        if n in COUNTS:
            waves = sum(number(w) * mp.cos(number(v[idx]) / 54) for w, v in t)
            out[n] = base * (fixed + phase0 * (idle + waves))
        evolved = []
        for w, v in t:
            e, b = v[:15, :], v[15:, :]
            b -= C.T * e / 3
            evolved.append((w, (e + C * b / 3).col_join(b)))
        t = evolved
    return out


def encode(z):
    return [
        int(mp.nint(SCALE * (1 - v) / 2)) for v in (z.real, -z.imag, -z.real, z.imag)
    ]


def decode(bank):
    a, b, c, d = bank
    return complex(c - a, b - d) / SCALE


def read_pair(pair):
    pos, neg = map(decode, pair)
    # Opposite signals are on the short branch. The same two records
    # also measure the local phase average without a blank copy.
    return -27 * phase(pos / neg), phase(pos * neg) / 2


def identify(h):
    # Formal ratio H02 H21 / (H01 H22). First nonzero powers are 2
    # in the numerator and 1 in the denominator.
    a, b = h[0, 2, 1], h[2, 1, 1]
    c, d = h[0, 1, 1], h[2, 2, 0]
    g = a * b / (c * d)
    r = h[0, 2, 2] / a + h[2, 1, 2] / b - h[0, 1, 2] / c - h[2, 2, 1] / d
    return 9 * (2 - r - g), 9 * (2 - r + 2 * g)


def predict(h, k4, k7):
    # Withhold the entire 2 -> 0 path. Formal identity
    # H20 H01 (1 - r z + z²) = g z H00 H21 holds with separate filters.
    g, r = (k7 - k4) / 27, 2 - (k7 + 2 * k4) / 27
    a = {j - 1: h[0, 1, j] for j in COUNTS[1:]}
    prod, path = {}, {}
    for n in COUNTS[1:]:
        rhs = sum(h[0, 0, j] * h[2, 1, n - j] for j in range(n))
        prod[n] = g * rhs + r * prod.get(n - 1, 0) - prod.get(n - 2, 0)
        path[n] = (prod[n] - sum(path[j] * a[n - j] for j in range(1, n))) / a[0]
    return path


def run(collider=None):
    receipt = src.run(collider)
    assert receipt == json.loads((src.HERE / "readings.json").read_text())
    _, start, edges, faces, D, C = src.fixture()
    rows = src.static(start, edges, D)[1]
    checked = check_operations(start, edges, faces, D, C, rows)
    propagation = flight(C)
    banks, predictions, phases, held = {}, {}, {}, {}
    gamma, energies, lead = {}, {}, {}
    with mp.workdps(50):
        for arm, k in (("A", 4), ("B", 7)):
            data, h = [], {}
            for j, (a, b) in enumerate(TARGET):
                idx = edges.index(tuple(sorted((a, b))))
                sign = 1 if a < b else -1
                assert C[idx, j] == sign and C[idx, :].dot(C[idx, :]) == 1
                bg = background(start, D, C, rows, k, idx, sign)
                for i in LAUNCH:
                    for n in COUNTS:
                        y = sign * propagation[n][idx, i]
                        pair = [
                            encode(bg[n] * mp.exp(-mp.j * u * number(y) / 54))
                            for u in (1, -1)
                        ]
                        assert min(abs(decode(p)) for p in pair) > 0.99
                        value, angle = read_pair(pair)
                        assert abs(value - float(y)) < 1e-8
                        h[i, j, n] = value
                        phases[arm, i, j, n] = angle
                        data.append([i, j, n, *pair])
            gamma[arm] = [round(h[i, i, 0] / 108, 13) for i in LAUNCH]
            lead[arm] = round(h[0, 2, 1] * h[2, 1, 1] / (h[0, 1, 1] * h[2, 2, 0]), 14)
            k4, k7 = identify(h)
            # Use the measured quadratic prices of the source, separately
            # from the angle decoder. This is a calibration check.
            a, b = (float(Q(row["work"])) for row in receipt["arms"])
            energy = a * src.clock(k4) - b * src.clock(k7)
            assert abs(energy - receipt["clock_difference"]) < 1e-8
            energies[arm] = round(energy, 12)
            assert abs(k4 - 4) < 1e-5 and abs(k7 - 7) < 1e-5
            predictions[arm] = [round(k4, 9), round(k7, 9)]
            blind = {key: x for key, x in h.items() if key[:2] != (2, 0)}
            out = predict(blind, k4, k7)
            held[arm] = [
                [n, round(value, 9), round(h[2, 0, n], 9)] for n, value in out.items()
            ]
            assert max(abs(h[2, 0, n] - value) for n, value in out.items()) < 1e-5
            banks[arm] = data
    shift = [
        round(1e9 * (phases["A", 0, j, 1] - phases["B", 0, j, 1]), 4) for j in range(3)
    ]
    assert shift[1] > 130 and shift[2] > 160
    return {
        **{
            key: receipt[key]
            for key in (
                "release",
                "run",
                "manifest_sha256",
                "lead",
                "lead_sha256",
                "clock_difference",
            )
        },
        "placements_checked": checked,
        "terminal_pairs": [list(e) for e in TARGET],
        "unit_launch_faces": list(LAUNCH),
        "receiver_order": ["source", "receiver", "wait", "plus", "minus"],
        "probability_scale": SCALE,
        "direct_phase_gain_0_2": gamma,
        "leading_ratio": lead,
        "recovered_mode_parameters": predictions,
        "energy_contrast_from_rates_and_prior_work": energies,
        "phase_A_minus_B_nanoradians_at_one": shift,
        "held_20_count_forecast_reading": held,
        "probabilities": banks,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if args.collider and not args.verify:
        parser.error("use --verify when also checking the Collider implementation")
    result = run(args.collider)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_text())
        print("Verified the two-way phase measurements.")
    else:
        print(json.dumps(result, indent=2))
