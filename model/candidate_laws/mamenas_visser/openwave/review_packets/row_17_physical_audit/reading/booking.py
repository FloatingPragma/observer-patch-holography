"""Joined and split four-port pulse work for independently calibrated services."""

import math
from functools import lru_cache

import numpy as np
from .banks import SIZES, IDENTITY, OPENWAVE, posting, triplet_turn
from ...row_17.daughter_spectroscopy.instrument import commissioned


@lru_cache
def quanta(s):
    basis, _ = commissioned()
    u = basis.conj().T @ triplet_turn((0, 1), s) @ basis
    h = np.diag([0.0, 1.0, 2.0])
    shifts = np.diag(u.conj().T @ h @ u - h).real
    np.testing.assert_allclose(shifts, [shifts[0], 0, -shifts[0]], atol=4e-14)
    return shifts[0]


def pulse(fraction, m):
    x = fraction
    purity = x * x + (1 - x) ** 2
    minus = (1 - purity) / 2
    if m is None:
        split = quanta(math.sqrt(1 + purity))
        joined = 0.0
    else:
        settings, cut = posting(m, (minus, 0, 0.5))
        _, intact = posting(m, (minus, minus, minus))
        shifts = np.array([quanta(s) for s in settings])
        split, joined = shifts @ cut, shifts @ intact
    return 2 * ((1 - x) * split + x * joined)


def native_joint_check(m):
    """Full two-contact energy at N=2,b=1, summing every live sign independently of the pilots."""
    b, _ = commissioned()
    q = [(0.0, 0.0, 0.0), (0.25, 0.25, 0.25), (0.25, 0.0, 0.5)]
    # A sign projects only the served pair. Summing the signs is the direct
    # random-unitary channel (rho + S rho S)/2, including spectator entanglement.
    sw = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    h = np.diag(np.add.outer(np.arange(3), np.arange(3)).ravel())
    split_mu = np.diag([0.0, 0.5, 0.5])
    cold = np.diag([1.0, 0.0, 0.0])
    pair = np.zeros(9)
    pair[[5, 7]] = 1 / math.sqrt(2)
    incoming = [np.kron(cold, cold), np.outer(pair, pair), np.kron(split_mu, cold)]
    out = []
    for minus, rho in zip(q, incoming, strict=True):
        settings, weights = posting(m, minus)
        value = 0
        for s, p in zip(settings, weights, strict=True):
            u = b.conj().T @ triplet_turn((0, 1), s) @ b
            both = np.kron(u, u)
            for sign in (1, -1):
                k = both @ (np.eye(9) + sign * sw) / 2
                value += p * np.trace(h @ k @ rho @ k.conj().T).real
        out.append(value)
    np.testing.assert_allclose(2 * out[2] - out[1] - out[0], pulse(0.5, m), atol=2e-13)


def booking_witness():
    # Pairs in different launches are independent. The marginal means alone
    # are identical for the two test colours, while their joint signs differ.
    sources = {
        "low_high": np.array([[0, 0, 0], [0, 0, 1], [0, 1, 0]]) / math.sqrt(2),
        "trace": IDENTITY / math.sqrt(3),
        "cyclic": np.roll(IDENTITY, 1, axis=1) / math.sqrt(3),
    }
    sw = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    result = {}
    for key, matrix in sources.items():
        a, b = matrix @ matrix.T, matrix.T @ matrix
        ray = matrix.ravel()
        live = np.vdot(ray, sw @ ray).real
        fresh = np.trace(sw @ np.kron(a, b)).real
        result[key] = {
            "one_port_purities": [np.trace(a @ a), np.trace(b @ b)],
            "live_minus": (1 - live) / 2,
            "fresh_minus": (1 - fresh) / 2,
        }
    return result


def acquire(mutate=False):
    import json

    targets = json.loads(
        (OPENWAVE / "row_17/daughter_spectroscopy/THRESHOLDS.json").read_text()
    )["MeV_value_and_standard_uncertainty"]
    curves = {}
    for size in (*SIZES, None):
        values = {
            f"{n},{k}": pulse(k / n, size) for n in (2, 3, 4) for k in range(n + 1)
        }
        anchor = targets["2H_Sn"][0] / values["2,1"]
        curves[str(size or "mean")] = {
            "rungs": values,
            "pulse_as_separation_MeV": {k: v * anchor for k, v in values.items()},
        }
    for size in (1, 8):
        native_joint_check(size)
    witness = booking_witness()
    samples = {}
    n = 2**20
    for seed in (176251, 176287):
        rng = np.random.default_rng(seed)
        lab = {}
        for name, w in witness.items():
            counts = {}
            for which in ("live_minus", "fresh_minus"):
                p = w["fresh_minus"] if mutate else w[which]
                v = rng.binomial(n, np.clip(p, 0, 1))
                counts[which] = [v, n - v]
            lab[name] = counts
        samples[str(seed)] = lab
    return {
        "physical_thresholds_MeV": targets,
        "witness": witness,
        "shots": n,
        "independent_sign_labs": samples,
        "matched_calorimeter": curves,
        "native_four_port_stations": register_pulses(),
    }


def pulse_spectrum(n, k, layout, s, *, reverse=False):
    from ...row_17.daughter_spectroscopy.inventory import occupied_pair_components
    from ...row_17.daughter_spectroscopy.instrument import sparse_initial

    # Spectator census conditions on the number of upper marks outside the live pair.
    basis, _ = commissioned()
    pair = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    active = basis.conj().T @ triplet_turn((0, 1), s) @ basis
    turn = np.kron(active, active)
    first = [turn @ (np.eye(9) + sgn * pair) / 2 for sgn in (1, -1)]
    second = (
        first
        if layout == "split"
        else [(np.eye(9) + sgn * pair) / 2 for sgn in (1, -1)]
    )
    bins = np.zeros(2 * n + 5)
    energy = np.indices((3, 3, 3, 3)).sum(axis=0).ravel()
    for levels, background, weight in occupied_pair_components(n, k):
        pairs = sorted({tuple(levels), tuple(reversed(levels))})
        arrangements = [
            (a, b, 0, 0) if layout == "joined" else (a, 0, b, 0) for a, b in pairs
        ]
        if reverse:
            arrangements = [(b, a, d, c) for a, b, c, d in arrangements]
        wave = sparse_initial(
            [(w, 1 / math.sqrt(len(arrangements))) for w in arrangements]
        )
        for left in first:
            for right in second:
                amplitude = (left @ wave @ right.T).ravel()
                bins[background : background + 9] += float(weight) * np.bincount(
                    energy, weights=abs(amplitude) ** 2, minlength=9
                )
    assert abs(bins.sum() - 1) < 1e-13
    return bins


def register_pulses():
    from fractions import Fraction
    from ...row_17.daughter_spectroscopy.inventory import gather
    from .banks import public_setting

    bank_size, starts = 2**40, 2**40
    tables = {}
    forms = {n: gather(n) for n in (2, 3, 4)}
    for seed in (172741, 172753):
        rng = np.random.default_rng(seed)
        lab = {}
        for n, form in forms.items():
            prefix = [
                float(Fraction(x))
                for x in [*form["first_refusal_in_order"], form["other_survivors"]]
            ]
            admit = float(Fraction(form["admission"]))
            for k in range(n + 1):
                arms = {}
                x = k / n
                mismatch = x * (1 - x)
                for label, means in (
                    ("split", (mismatch, 0.0, 0.5)),
                    ("joined", (mismatch, mismatch, mismatch)),
                ):
                    calibration = [int(rng.binomial(bank_size, p)) for p in means]
                    setting = public_setting(calibration, bank_size)
                    bins = pulse_spectrum(n, k, label, setting)
                    np.testing.assert_allclose(
                        pulse_spectrum(n, k, label, setting, reverse=True),
                        bins,
                        atol=2e-14,
                    )
                    assert abs(pulse_spectrum(n, k, label, 0)[n + k] - 1) < 2e-14
                    p = np.r_[prefix, admit * bins]
                    np.testing.assert_allclose(p.sum(), 1.0, atol=1e-13)
                    # Draw admitted counts first so a tiny round-off residual cannot seed an impossible energy.
                    accepted = rng.binomial(starts, admit)
                    fail = rng.multinomial(
                        starts - accepted, np.array(prefix) / sum(prefix)
                    )
                    measured = rng.multinomial(accepted, bins / bins.sum())
                    arms[label] = {
                        "minus_AA_BB_AB": calibration,
                        "posted_s": setting,
                        "first_refusals_then_elsewhere": fail,
                        "complete_energy_counts_from_heralds": measured,
                        "energy_distribution_given_herald": bins,
                    }
                lab[f"{n},{k}"] = arms
        tables[str(seed)] = lab
    return {
        "original_starts_per_arm": starts,
        "copies_per_sign_bank": bank_size,
        "formation": forms,
        "stations": tables,
    }
