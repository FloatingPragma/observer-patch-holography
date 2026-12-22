"""Physical adjacent-port exchange of a hand, an owner nonce and the patch's entire sharp memory."""

from functools import cache
from math import isqrt
from itertools import pairwise

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from ...clock_readout import signed_error
from ...row_02.acquisition import mode_frame
from ..radar_frames import rail
from .trains import N, local_pair

SHOTS = 2**22
MEANS = 8192
RADIUS = np.sqrt(2) * signed_error(SHOTS, MEANS)
WORD_BITS = 9
CAPACITY = 2
POWERS = 1 << np.arange(WORD_BITS)
PATH = rail.geodesic()


def put_words(words):
    if np.min(words) < 0 or np.max(words) >= 1 << WORD_BITS:
        raise ValueError("event memory out of capacity")
    return ((words[:, :, None] & POWERS) != 0).astype(np.uint8)


def get_words(bank):
    """Each bit is stored as one sharp sector of a separate register at this patch."""
    return bank @ POWERS


@cache
def operation(pos, s, sector=0):
    site = PATH[pos + 32]
    here = site % 12
    edge = next(e if e[0] == here else e[::-1] for e in law.LABELLING if here in e)
    a, b = mode_frame(edge, sector, s)
    basis = np.stack([a, b], axis=1)
    k = law.seam_kraus(edge, s)[sector]
    m = basis.conj().T @ k @ basis
    if np.linalg.norm(k @ basis - basis @ m) > 1e-12:
        raise ValueError("the travel hand leaves its enrolled material sector")
    return m


def xy(ket, rng):
    z = 2 * ket[0].conjugate() * ket[1]
    banks = [
        [int(n), int(SHOTS - n)]
        for v in (z.real, z.imag)
        for n in [rng.binomial(SHOTS, np.clip((1 + v) / 2, 0, 1))]
    ]
    return {"quadratures": banks, "angle": float(np.angle(z))}


def disk(banks):
    return complex(*[(a - b) / (a + b) for a, b in banks["quadratures"]])


def whole_ticks(ledger):
    values = [int(u) * int(v) for u, v in ledger]
    if len(values) == 1:
        return isqrt(values[0])
    if len(values) != 2:
        raise ValueError("the clock holds one or two legs")
    a, b = values
    candidate = isqrt(a) + isqrt(b) + 1
    rest = candidate**2 - a - b
    return candidate if rest <= 0 or rest**2 <= 4 * a * b else candidate - 1


class Patch:
    def __init__(self, tap, rng):
        base, ok = local_pair(tap)
        words = np.zeros((N, 5 + 2 * CAPACITY), dtype=np.int64)
        words[:, 0] = rng.integers(1, 250, N)  # Private persistent owner nonce.
        words[:, 1:3] = base
        self.bits = put_words(words)
        self.valid = ok.copy()
        self.hands = [np.ones(2, complex) / np.sqrt(2) for _ in (0, 1)]

    def book(self, pos, s, count=1):
        self.hands = [
            np.linalg.matrix_power(operation(pos, s, b), count) @ hand for b, hand in enumerate(self.hands)
        ]

    def finish(self, tap, pos, s, mode):
        words = get_words(self.bits)
        current, ok = local_pair(tap)
        self.valid &= ok
        idx = np.flatnonzero(self.valid)
        if not len(idx):
            raise ValueError("no admitted clock owner")
        count = int(words[idx[0], 3])
        if count >= CAPACITY:
            raise ValueError("elapsed history is full")
        differences = current[idx] - words[idx, 1:3]
        if np.any(differences < 0):
            raise ValueError("out-of-order time service")
        words[idx, 1:3] = current[idx]
        words[idx, 3] += 1
        words[idx, 5 + 2 * count : 7 + 2 * count] = differences
        ledger = words[idx, 5 : 7 + 2 * count].reshape(len(idx), -1, 2)
        real = np.sqrt(ledger[:, :, 0] * ledger[:, :, 1]).sum(axis=1)
        ticks = np.array([whole_ticks(two_records) for two_records in ledger])
        new = ticks - words[idx, 4]
        if np.any(new != new[0]):
            raise ValueError("owners' independently decoded histories disagree")
        if mode == "pulse":
            self.book(pos, s, int(new[0]))
        words[idx, 4] = ticks
        self.bits = put_words(words)
        return {
            "serial_steps": differences[0].tolist(),
            "elapsed": float(real[0]),
            "whole_ticks": int(ticks[0]),
            "accepted": len(idx),
        }


def journey(name, duration, returning, taps, s, mode, rng, *, routed=True):
    """One actual live slot, carried by SWAP in the calibrated local material basis."""
    slots = {0: Patch(taps[(0, 0)], rng)}
    enrollment = get_words(slots[0].bits)[:, 0].copy()
    posts = list(range(duration + 1))
    route = [rail.position(name, t) for t in posts]
    if returning:
        route += route[-2::-1]
    stops = []
    history = []
    for t, (prior, now) in enumerate(pairwise(route), 1):
        if now != prior:
            a, b = PATH[prior + 32], PATH[now + 32]
            if abs(now - prior) != 1:
                raise ValueError("nonadjacent register motion")
            left, right = slots.get(prior), slots.get(now)
            if routed:
                slots[prior], slots[now] = right, left
            history.append([t, a, b, int(slots.get(now) is not None)])
        if slots.get(now) is None:
            return {"refused_at_epoch": t, "exchange_path": history}, None, None
        patch = slots[now]
        if mode == "ordinary":
            patch.book(now, s)
        if t == duration or t == len(route) - 1:
            entry = patch.finish(taps[t, now], now, s, mode)
            stops.append(
                {
                    **entry,
                    "port": PATH[now + 32],
                    "ramsey": xy(patch.hands[0], rng),
                    "second_material_ramsey": xy(patch.hands[1], rng),
                }
            )
    if any(get_words(patch.bits)[patch.valid, 0] != enrollment[patch.valid]):
        raise ArithmeticError("the home enrollment and returned owner nonce differ")
    return {"stops": stops, "exchange_path": history, "final_port": PATH[32 + route[-1]]}, patch, enrollment


@cache
def label_probabilities(s):
    edge = next(e for e in law.LABELLING if PATH[32] % 12 in e)
    out = []
    for sector in (0, 1):
        v = np.eye(6)[3 * sector]
        rho = law.channel(law.seam_kraus(edge, s), np.outer(v, v))
        p = float(np.trace(law.SECTORS[1] @ rho).real)
        if abs(p - sector) > 1e-12:
            raise ArithmeticError("local sharp latch changed a label")
        out.append(round(p))
    return np.array(out)


def shared_reunion(home, traveller, s, rng, *, mutate=False):
    ok = home.valid & traveller.valid
    h, t = (get_words(p.bits)[ok] for p in (home, traveller))
    # Commit the two actual material X-sign readings and both complete encoded owner histories.
    counts = []
    for patch in (home, traveller):
        p = (1 + (2 * patch.hands[0][0].conjugate() * patch.hands[0][1]).real) / 2
        counts.append(rng.binomial(1, p, int(ok.sum())))
    original = np.column_stack([h, t, *counts])
    latch = put_words(original)
    p = label_probabilities(s)
    committed = rng.binomial(1, p[latch]).astype(np.uint8)
    first = get_words(committed)
    latch = committed
    if mutate:
        latch[:, 0, 0] ^= 1
    second = get_words(rng.binomial(1, p[latch]))
    same = (first == second).all(axis=1)
    return {
        "both_read": len(first),
        "all_starts": N,
        "identical_complete_records": int(same.sum()),
        "examples": [r.tolist() for r in first[:2]],
        "home_whole_ticks": int(h[0, 4]),
        "traveller_whole_ticks": int(t[0, 4]),
        "home_history": h[0, 5:].tolist(),
        "travel_history": t[0, 5:].tolist(),
        "flat_X_click_histogram": np.bincount(2 * counts[0] + counts[1], minlength=4).tolist(),
    }


def tags(s, rng):
    # Source is a sharp second-sector defect at home, with a first-sector vacuum at the boosted location.
    result = []
    for launch_tag in (0, 1, 2):
        counts = []
        for pos, time, sector in ((0, 8, 1), (6, 10, 0)):
            v = np.eye(6)[3 * sector + launch_tag]
            density = np.outer(v, v)
            edge = next(e for e in law.LABELLING if PATH[pos + 32] % 12 in e)
            for _ in range(time):
                density = law.channel(law.seam_kraus(edge, s), density)
            p = np.trace(law.SECTORS[1] @ density).real
            if abs(p - sector) > 1e-12:
                raise ArithmeticError("the native sharp sector moved")
            plus = int(rng.binomial(SHOTS, round(float(p))))
            counts.append([plus, SHOTS - plus])
        result.append({"internal_axis": launch_tag, "rest_and_boosted_sector_counts": counts})
    return result


def acquire(taps, s, speeds, rng):
    # Two independent one-gate material standards use freshly prepared modes.
    standards = [xy(operation(0, s, sector) @ (np.ones(2) / np.sqrt(2)), rng) for sector in (0, 1)]
    reunions = {}
    for f, duration in (("east", 10), ("west", 10), ("slow_east", 12), ("slow_west", 12)):
        home, h, _ = journey("home", duration, True, taps, s, "pulse", rng)
        travel, t, _ = journey(f, duration, True, taps, s, "pulse", rng)
        absent, _, _ = journey(f, duration, True, taps, s, "pulse", rng, routed=False)
        pair = shared_reunion(h, t, s, rng)
        if (
            pair["identical_complete_records"] != pair["both_read"]
            or pair["home_whole_ticks"] <= pair["traveller_whole_ticks"]
        ):
            raise ArithmeticError("returned local owners lost the recorded clock inequality")
        observed = speeds[f]
        dt = observed["radar_elapsed"]
        dx = observed["signed_radar_distance"]
        home_elapsed = pair["home_whole_ticks"]
        predicted = isqrt(home_elapsed**2 * (dt**2 - dx**2)) // dt
        if predicted != pair["traveller_whole_ticks"]:
            raise ArithmeticError("optical forecast of home reunion failed")
        phase_checks = []
        for standard, key in zip(standards, ("ramsey", "second_material_ramsey"), strict=True):
            measured = disk(travel["stops"][-1][key])
            reference = disk(standard)
            phase = np.angle(reference)
            radius = np.arcsin(RADIUS / abs(reference))
            residual = float(abs(measured - np.exp(1j * predicted * phase)))
            allowance = RADIUS + predicted * radius
            if residual > allowance:
                raise ArithmeticError("independent material hand missed the optical forecast")
            phase_checks.append({"difference": residual, "bound_99": float(allowance)})
        reunions[f] = {
            "independent_home_radar": observed,
            "forecast_whole_ticks": predicted,
            "two_material_phase_checks": phase_checks,
            "home": home,
            "traveller": travel,
            "local_latch": pair,
            "lost_exchange": absent,
            "changed_latch": shared_reunion(h, t, s, rng, mutate=True),
        }
    action = {}
    for mode in ("pulse", "ordinary"):
        runs = {
            f: journey(f, 8 if f == "home" else 10, False, taps, s, mode, rng)[0]
            for f in ("home", "east", "west")
        }
        differences = {}
        for f in ("east", "west"):
            z = disk(runs[f]["stops"][0]["ramsey"]) - disk(runs["home"]["stops"][0]["ramsey"])
            differences[f] = [max(0.0, abs(z) - 2 * RADIUS), abs(z) + 2 * RADIUS]
            if (differences[f][0] == 0) != (mode == "pulse"):
                raise ArithmeticError("prepared scalar phase arms did not separate")
        action[mode] = {"runs": runs, "mismatch_99": differences}
    return {
        "material_one_step_standards": standards,
        "reunions": reunions,
        "phase_response": action,
        "native_unrouted_source": tags(s, rng),
    }
