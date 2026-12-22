"""Realize the two-data-register operator by carrying all five triplets."""

from itertools import product
import math

import numpy as np
from scipy.optimize import brentq
from model.candidate_laws.mamenas_visser import candidate as law
from ...row_31.spectral_audit.source_check import chart_rotations

IDENTITY = np.eye(4)
SWAP = IDENTITY.reshape(2, 2, 4).swapaxes(0, 1).reshape(4, 4)
SYM = (IDENTITY + SWAP) / 2
ANTI = (IDENTITY - SWAP) / 2
FRAME_KEYS = (0, 7)
PILOTS = 2**44
ORIGINAL_STARTS = 2**35
SEEDS = (175321, 175327)
SIGNS = tuple(product((1, -1), repeat=2))


def rotation(s):
    return law.seam_kraus((2, 3), s)[0][:3, :3]


def gap(s):
    return max(abs(np.angle(np.linalg.eigvals(rotation(s)))))


def commission(u, liquid, rng, flip=False, park=False, visits=3):
    # The two diagonal physical stocks keep their populations on every application.
    w = 1 / (2 + u)
    occupied = np.array([2 * w, u * w, 0.0])
    s0 = brentq(lambda x: visits * gap(x) - liquid, 0.0, math.sqrt(2))
    t = s0 / math.sqrt(1 + occupied @ occupied)
    assert 0 <= t <= 1
    neighbour = (1 - t) * occupied + t * np.array([0, 0, 1.0])
    probabilities = [
        (1 - occupied @ occupied) / 2,
        (1 - neighbour @ neighbour) / 2,
        (1 - occupied @ neighbour) / 2,
    ]
    counts = [int(rng.binomial(PILOTS, p)) for p in probabilities]
    aa, bb, ab = counts
    s = math.sqrt(float(np.clip(2 * (2 * ab - aa - bb) / PILOTS, 0, 2)))
    unitary = rotation(0.0 if park else s)
    # Analyzer commissioning uses the actual posted axis; leave the park control's analyzer unchanged.
    vals, vec = np.linalg.eig(rotation(s))
    blank = vec[:, np.argmin(abs(vals - 1))]
    mark = vec[:, np.argmax(np.angle(vals)) if flip else np.argmin(np.angle(vals))]
    blank = blank / np.linalg.norm(blank)
    mark = mark / np.linalg.norm(mark)
    total = np.linalg.matrix_power(unitary, visits)
    z = np.vdot(mark, total @ mark)
    np.testing.assert_allclose(total @ blank, blank, atol=2e-13)
    np.testing.assert_allclose(total @ mark, z * mark, atol=2e-13)
    return {
        "turns": visits,
        "target_clock_angle": liquid,
        "target_s": s0,
        "observed_s": s,
        "probabilities_AA_BB_AB": probabilities,
        "minus_AA_BB_AB": counts,
        "hand_populations": occupied,
        "other_populations": neighbour,
        "circular_phase": float(np.angle(z)),
        "settings_frozen": True,
    }, (blank, mark, total, z)


def code(frame):
    return np.kron(frame[:, :2], frame[:, :2])


def maps(u, hand, frame, *, dephase=False):
    blank, mark, turn, z = hand
    w = 1 / (2 + u)
    inputs = code(frame)
    auxiliary = np.array(
        [
            math.sqrt(w) * np.einsum("i,j,k->ijk", frame[:, j], np.eye(3)[:, j], h)
            for j, h in enumerate((blank, blank, math.sqrt(u) * mark))
        ]
    )
    analyzer = auxiliary.sum(axis=0)
    components = auxiliary if dephase else [analyzer]
    output = {}
    for first, second in SIGNS:
        effects = []
        returns = []
        for component in components:
            live = np.einsum("abj,mrh->abmrhj", inputs.reshape(3, 3, 4), component)
            # Both observed AA,BB signs were negative. Zero booking makes the
            # native endpoint service identity on the complete first-sector code.
            live = (live + first * live.swapaxes(0, 2)) / 2
            live = (live + second * live.swapaxes(1, 2)) / 2
            live = np.einsum("gh,abmrhj->abmrgj", turn, live)
            flat = live.reshape(-1, 4)
            effects.append(flat.conj().T @ flat)
            selected = np.einsum("mrh,abmrhj->abj", analyzer.conj(), live).reshape(9, 4)
            k = inputs.conj().T @ selected
            np.testing.assert_allclose(selected, inputs @ k, atol=2e-13)
            returns.append(k)
        if not dephase:
            predicted = (
                w
                * ((2 + u * z + first + second) * IDENTITY + first * second * SWAP)
                / 4
            )
            np.testing.assert_allclose(returns[0], predicted, atol=2e-13)
        output[first, second] = (sum(effects), returns)
    np.testing.assert_allclose(
        sum(eff for eff, _ in output.values()), IDENTITY, atol=2e-13
    )
    return output


def tomography(maps):
    left = IDENTITY[:, 2]
    right = IDENTITY[:, 1]
    even = (left + right) / math.sqrt(2)
    odd = (left - right) / math.sqrt(2)
    x = (even + odd) / math.sqrt(2)
    y = (even + 1j * odd) / math.sqrt(2)
    # Shared outcomes are normalized to entering both actual comparisons. Every
    # other crossing sign and the failed auxiliary return remain distinct.
    states = {
        "even": even,
        "odd": odd,
        "vacuum": IDENTITY[:, 0],
        "two": IDENTITY[:, 3],
        "left": left,
        "right": right,
        "imag_exchange": (even + 1j * odd) / math.sqrt(2),
    }
    rows = {}
    for name, v in states.items():
        entries = {}
        for signs, (effect, ops) in maps.items():
            sign = float(np.vdot(v, effect @ v).real)
            waves = [k @ v for k in ops]
            yes = sum(float(np.vdot(a, a).real) for a in waves)
            entries["".join("+" if s == 1 else "-" for s in signs)] = [
                yes,
                max(0.0, sign - yes),
            ]
            if signs == (-1, -1):
                checks = {}
                for axis, analyzer in (
                    ("parity_X", x),
                    ("parity_Y", y),
                    ("left", left),
                    ("even", even),
                ):
                    pos = sum(abs(np.vdot(analyzer, a)) ** 2 for a in waves)
                    checks[axis] = [pos, max(0.0, yes - pos)]
        rows[name] = (entries, checks)
    return rows


def draw(rng, n, probs):
    p = np.maximum(probs, 0.0)
    assert abs(sum(p) - 1) < 1e-11
    return rng.multinomial(n, p / sum(p)).tolist()


def run(mutate=False):
    rotations = chart_rotations()
    sterile = np.eye(6)
    # Check the ordinary service at both actual edges after the public zero post.
    for edge in ((0, 1), (0, 7)):
        assert tuple(sorted(edge)) in {tuple(x) for x in law.LABELLING}
        p, q = law.seam_kraus(edge, 0)
        np.testing.assert_array_equal(p, sterile * law.SECTORS[0])
        np.testing.assert_array_equal(q, sterile * law.SECTORS[1])
    result = {}
    for key, seed in zip(FRAME_KEYS, SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        modes = {}
        for name, u, angle, flip, park, dephase in (
            ("balanced", 1, math.pi / 2, False, mutate, False),
            ("conjugate", 1, math.pi / 2, True, False, False),
            ("equal_stock", 1, math.pi / 2, False, True, False),
            ("dephased", 1, math.pi / 2, False, False, True),
            ("short_clock", 1, math.pi / 3, False, False, False),
            ("weak_exchange", 8, math.pi / 2, False, False, False),
            ("fine_clock", 65536, math.pi / 2, False, False, False),
            ("odd_energy_read", 1, math.pi, False, False, False),
        ):
            cal, hand = commission(
                u, angle, rng, flip, park, visits=6 if name == "odd_energy_read" else 3
            )
            read = maps(u, hand, rotations[key], dephase=dephase)
            starts = 2**50 if name == "fine_clock" else ORIGINAL_STARTS
            # Separate calibration copies verify both the weights and off-diagonal return sensitivity.
            witness_rng = np.random.default_rng(seed + len(modes) + 400001)
            weights = np.array([1, 1, u]) / (2 + u)
            weight_counts = draw(witness_rng, PILOTS, weights)
            polarizers = {}
            for j, k in ((0, 1), (0, 2), (1, 2)):
                for lab, phase in (("plus", 1), ("minus", -1), ("circular", 1j)):
                    prob = (
                        abs(math.sqrt(weights[j]) + phase * math.sqrt(weights[k])) ** 2
                        / 2
                    )
                    polarizers[f"{j},{k},{lab}"] = draw(
                        witness_rng, PILOTS, [prob, 1 - prob]
                    )
            sample = {}
            for prep, (tabs, checks) in tomography(read).items():
                conditional = np.array([v for entry in tabs.values() for v in entry])
                # The four like-stock flags cost original attempts. Read them before the payload is compared.
                readiness = np.array(
                    [
                        np.prod([1 / 3 if flag else 2 / 3 for flag in word])
                        for word in product((0, 1), repeat=4)
                    ]
                )
                bins = np.r_[readiness[:-1], readiness[-1] * conditional]
                observed = draw(rng, starts, bins)
                selected = {}
                accepted = tabs["--"][0]
                if prep in ("left", "right", "imag_exchange"):
                    for axis, probs in checks.items():
                        selected[axis] = draw(
                            rng,
                            starts,
                            [
                                probs[0] / 81,
                                probs[1] / 81,
                                (1 - accepted) / 81,
                                80 / 81,
                            ],
                        )
                sample[prep] = {
                    "conditional_sign_return_or_fail": tabs,
                    "all_15_unready_then_8_live": observed,
                    "terminal_plus_complement_other_live_unready": selected,
                }
            # Independent Ramsey receiver on the hand before either data sign is read.
            z = hand[-1]
            hands = {
                xy: draw(
                    rng,
                    2**34,
                    [(1 + min(1, max(-1, d))) / 2, (1 - min(1, max(-1, d))) / 2],
                )
                for xy, d in (("X", z.real), ("Y", z.imag))
            }
            modes[name] = {
                "u": u,
                "starts_per_cohort": starts,
                "auxiliary_label_counts": weight_counts,
                "return_polarizer_standards": polarizers,
                "angular_calibration": cal,
                "hand_XY": hands,
                "preparations": sample,
            }
        result[str(seed)] = {"frame_key": key, "modes": modes}
    return {
        "original_starts_per_cohort": ORIGINAL_STARTS,
        "pilots_per_sign": PILOTS,
        "standalone_hand_starts": 2**34,
        "data_ports": [1, 7],
        "mediator": 0,
        "hand_seam_labels": [2, 3],
        "stored_reference": 4,
        "stations": result,
    }
