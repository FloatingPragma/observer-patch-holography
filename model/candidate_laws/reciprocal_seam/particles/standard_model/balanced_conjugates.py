"""Clocked signed transport from local weak turns on a stationary balanced guide."""

import argparse
from math import log, sqrt
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from .conjugate_release import source_chart

OUT = Path(__file__).with_name("balanced-conjugates.json")
LENGTH = 8
ISSUED = 2**25
TIMES = (0, 1, 2, 4, 8, 16, 32)
SEED = 2026120305


def normalized(v):
    return v / np.linalg.norm(v)


def clean(v):
    return round(float(v), 10)


def instruments():
    words = np.arange(1 << LENGTH)
    loads = np.array([int(w).bit_count() for w in words])
    receiver_load = np.array([(int(w) >> 4).bit_count() for w in words])
    swaps = []
    for i in range(LENGTH - 1):
        different = ((words >> i) ^ (words >> (i + 1))) & 1
        swaps.append(words ^ (different * (3 << i)))
    ident = np.eye(len(words), dtype=int)
    bonds = [ident - ident[:, swap] for swap in swaps]
    full = sum(bonds)
    held = full - bonds[3]
    complement = words ^ (len(words) - 1)
    assert all(np.array_equal(swap[complement], complement[swap]) for swap in swaps)
    ref = normalized((loads == LENGTH // 2).astype(float))
    placements = np.flatnonzero(loads == LENGTH // 2)
    # Each distinct filling is reachable by adjacent swaps on the path.
    # Enroll one equal coherent control branch per different placement,
    # perform its adjacent swaps, then project back onto the equal controller.
    gain = len(placements)
    routed = np.zeros(len(words))
    for mask in placements:
        trial = (1 << (LENGTH // 2)) - 1
        for start, end in reversed(
            list(
                zip(
                    range(LENGTH // 2),
                    (i for i in range(LENGTH) if mask & (1 << i)),
                    strict=True,
                )
            )
        ):
            for j in range(start, end):
                trial = swaps[j][trial]
        assert trial == mask
        routed[trial] += 1 / gain
    assert gain == 70 and np.isclose(np.vdot(routed, routed), 1 / 70)
    assert np.allclose(normalized(routed), ref)
    assert np.all(full @ (loads == LENGTH // 2).astype(int) == 0)
    assert np.array_equal(ref[complement], ref)
    assert np.all(loads[np.nonzero(full)[0]] == loads[np.nonzero(full)[1]])
    return words, loads, receiver_load, swaps, full, held, complement, ref


def source(sign, words, loads, ref):
    # Negative electric source adds one lower stock, positive removes one.
    required = 0 if sign == -1 else 3
    pair = (words & 3) == required
    selected = np.where(pair, ref, 0)
    assert np.isclose(np.vdot(selected, selected), 3 / 14)
    sham = normalized(selected)
    left, right = words ^ 1, words ^ 2
    active = normalized(sham[left] - sham[right])
    # Independently act with the relative local raising/lowering operator
    # directly on the original stationary preparation. The factor 1/2 is the
    # two-arm source selector. Its success probability already includes 3/14.
    changing = loads == LENGTH // 2 - sign
    kref = np.where(changing, (ref[left] - ref[right]) / 2, 0)
    assert np.isclose(np.vdot(kref, kref), 3 / 28)
    assert np.allclose(normalized(kref), active)
    assert np.all(loads[active != 0] == LENGTH // 2 - sign)
    assert np.all(loads[sham != 0] == LENGTH // 2)
    reduced = lambda v: v.reshape(16, 16) @ v.reshape(16, 16).T
    assert np.allclose(reduced(active), reduced(sham))
    return active, sham


def clock(matrix, v):
    e, rotation = eigh(matrix / 2)
    coefficients = rotation.T @ v
    return [rotation @ (np.exp(-1j * t * e) * coefficients) for t in TIMES]


def spectral_orbital(words, loads, full, active, states, remote_swap):
    # On all 256 configuration rows, the single-lowered coordinate
    # embedding intertwines every transposition. The constant direction is
    # absent for the two-port difference, even though the reference is correlated.
    f = ((words[:, None] >> np.arange(LENGTH)) & 1) * (loads == 5)[:, None]
    laplacian = np.zeros((LENGTH, LENGTH), int)
    for i in range(LENGTH - 1):
        laplacian[np.ix_([i, i + 1], [i, i + 1])] += [[1, -1], [-1, 1]]
    assert np.array_equal(full @ f, f @ laplacian)
    orbital = normalized(np.eye(LENGTH)[0] - np.eye(LENGTH)[1])
    assert np.allclose(normalized(f @ orbital), active)
    es, modes = eigh(laplacian / 2)
    assert np.allclose(es, 1 - np.cos(np.pi * np.arange(LENGTH) / LENGTH))
    weights = abs(modes.T @ orbital) ** 2
    assert weights[0] < 1e-28 and min(weights[1:]) > 0
    for v, t in zip(states, TIMES, strict=True):
        orb = modes @ (np.exp(-1j * t * es) * (modes.T @ orbital))
        assert np.allclose(v, f @ orb / np.linalg.norm(f @ orbital), atol=1e-12)
        assert np.isclose(
            abs(orb[-1] - orb[-2]) ** 2 / 2,
            np.linalg.norm((v - v[remote_swap]) / 2) ** 2,
        )
    return {
        "clock_energies": list(map(clean, es)),
        "prepared_spectral_weights": list(map(clean, weights)),
    }


def charge_and_pair(v, receiver_load, swap, rng, ref=False):
    # The remote pair's exchange sign commutes with the regional weak charge.
    # Every entry is consequently a pair of simultaneous terminal readings.
    p = np.stack(
        [
            np.bincount(
                receiver_load, weights=abs((v + s * v[swap]) / 2) ** 2, minlength=5
            )
            for s in (1, -1)
        ],
        axis=1,
    )
    assert np.isclose(p.sum(), 1)
    pre = ISSUED if ref else int(rng.binomial(ISSUED, 3 / 14))
    accepted = ISSUED if ref else int(rng.binomial(pre, 0.5))
    clicks = rng.multinomial(accepted, p.ravel() / p.sum()).reshape(5, 2)
    q = -np.arange(5)
    return {
        "issued": ISSUED,
        "source_pair_heralds": pre,
        "accepted": accepted,
        "receiver_by_lower_count_then_even_odd": clicks.tolist(),
        "mean_regional_Q": clean(q @ clicks.sum(axis=1) / accepted),
        "ideal_regional_Q": clean(q @ p.sum(axis=1)),
        "odd_fraction": clean(clicks[:, 1].sum() / accepted),
        "ideal_odd_fraction": clean(p[:, 1].sum()),
    }


def energy(v, swaps, rng, ref=False):
    # Every site is singly occupied, so every load-contrast result is zero.
    accepted, odd = [], []
    for b in swaps:
        m = ISSUED if ref else int(rng.binomial(rng.binomial(ISSUED, 3 / 14), 0.5))
        accepted.append(m)
        odd.append(
            int(rng.binomial(m, np.clip(np.linalg.norm((v - v[b]) / 2) ** 2, 0, 1)))
        )
    radius = sqrt(log(2 * 256 / 0.01) * sum(1 / m for m in accepted) / 2)
    return {
        "accepted": accepted,
        "odd_clicks_by_bond": odd,
        "mean": clean(sum(c / m for c, m in zip(odd, accepted))),
        "simultaneous_99_radius": clean(radius),
    }


def diff(a, b):
    radius = 4 * sqrt(log(2 * 256 / 0.01) * (1 / a["accepted"] + 1 / b["accepted"]) / 2)
    return {
        "Q": clean(a["mean_regional_Q"] - b["mean_regional_Q"]),
        "ideal_Q": clean(a["ideal_regional_Q"] - b["ideal_regional_Q"]),
        "simultaneous_99_radius": clean(radius),
    }


def run():
    birth, _, _, chart = source_chart()
    words, loads, region, swaps, full, held, complement, ref = instruments()
    rng = np.random.default_rng(SEED)
    branches = {s: source(s, words, loads, ref) for s in (-1, 1)}
    neg, pos = branches[-1], branches[1]
    assert np.allclose(neg[0][complement], pos[0]) and np.allclose(
        neg[1][complement], pos[1]
    )
    results = {
        "birth": birth,
        "eight_port_path": chart["minimal"],
        "source_ports": chart["minimal"][:2],
        "remote_pair": chart["minimal"][-2:],
        "seed": SEED,
        "energy_unit": "native exchange",
        "equal_placement_reference_control": {
            "coherent_placements": 70,
            "accepted_probability": "1/70",
            "detector_starts_follow_this_herald": True,
        },
        "reference_energy": energy(ref, swaps, rng, True),
        "reference_readout": charge_and_pair(ref, region, swaps[-1], rng, True),
        "branches": {},
    }
    spectra = {}
    for sign, (active, sham) in branches.items():
        assert np.isclose(active @ full @ active / 2, 5 / 4)
        assert np.isclose(sham @ full @ sham / 2, 1 / 3)
        results["branches"][str(sign)] = {
            "global_excess_Q": sign,
            "source_energy": energy(active, swaps, rng),
            "matched_sham_energy": energy(sham, swaps, rng),
        }
        for name, H in (("free", full), ("parked_gateway", held)):
            flight, control = clock(H, active), clock(H, sham)
            if name == "free" and sign == -1:
                results["relative_orbital"] = spectral_orbital(
                    words, loads, full, active, flight, swaps[-1]
                )
            if sign == -1:
                spectra[name] = flight, control
            else:
                for v, w in zip(
                    flight + control, spectra[name][0] + spectra[name][1], strict=True
                ):
                    assert np.allclose(v, w[complement], atol=1e-12)
            readings = []
            for t, v, w in zip(TIMES, flight, control, strict=True):
                assert np.isclose(v.conj() @ H @ v / 2, active @ H @ active / 2)
                a = charge_and_pair(v, region, swaps[-1], rng)
                b = charge_and_pair(w, region, swaps[-1], rng)
                difference = diff(a, b)
                if name == "parked_gateway" or t == 0:
                    assert (
                        difference["ideal_Q"] == 0
                        and a["ideal_odd_fraction"] == b["ideal_odd_fraction"] == 0
                    )
                readings.append(
                    {
                        "clock": t,
                        "active": a,
                        "matched_sham": b,
                        "active_minus_matched_sham": difference,
                        "active_minus_stationary_reference": diff(
                            a, results["reference_readout"]
                        ),
                    }
                )
            results["branches"][str(sign)][name] = readings
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    result = run()
    if args.verify:
        if result != json.loads(OUT.read_bytes()):
            raise SystemExit(
                "Signed balanced-guide receipt differs from the documented replay."
            )
        print(
            "Verified full 256-word transport, exact orbital embedding, joint signed charges and held controls."
        )
    else:
        OUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
