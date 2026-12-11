"""Read a retarded phase with two separated restored material routes."""

import argparse
import json
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import asin, atan2, ceil, cos, floor, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from ....observer_tests.photon.charge_loop_quantum import measure as sender
from ...row_29.occupation_counters import measure as occupation


HERE = Path(__file__).resolve().parent
PICO = 10**12
WAITS = tuple(sorted(set(range(24)) | set(range(0, 91, 5))))
RATES = {"h1_3": Fraction(1, 3), "h1_4": Fraction(1, 4)}
BANK_LIMIT = 4096
SCORE_ROUNDING = 10**14
N_DIRECT = 2**35
N_HERALD = 2**40


class OpticalRoom:
    """Canonical face coordinates on the surveyed aperture, including the comparison law."""

    def __init__(self, incidence, h):
        self.C = incidence
        self.K = incidence.T @ incidence
        self.k, self.V = np.linalg.eigh(self.K)
        self.h = float(h)
        self.nu = np.sqrt(self.k - self.h**2 * self.k**2 / 4)
        self.phase = np.exp(-2j * np.arcsin(self.h * np.sqrt(self.k) / 2))

    def history(self, edges):
        a = np.zeros(3)
        b = np.zeros(3)
        for pulse in edges:
            a += np.linalg.solve(self.K, self.C.T @ pulse)
            b -= self.h * self.K @ a
            a += self.h * b
        a, b = self.V.T @ a, self.V.T @ b
        scale = np.sqrt(self.nu)
        return (a * scale + 1j * (b - self.h * self.k * a / 2) / scale) / sqrt(2 * sender.KAPPA)


@cache
def build_room(h):
    baseline, wiring, (forward, backward, probe), routes = sender.setup()
    room = OpticalRoom(baseline.C, h)
    zeros = [np.zeros_like(probe[0])] * 4
    loop = sender.spaced(probe, 7)
    receive = loop + zeros + loop + zeros + loop
    closed = [sender.spaced(word, 7) for word in (forward, backward)]
    tag = {k: room.history(v) for k, v in zip(("forward", "backward"), closed, strict=True)}
    beta = room.history(receive)
    if h == RATES["h1_3"]:
        for name, pulse in zip(tag, closed, strict=True):
            np.testing.assert_allclose(tag[name], baseline.history(pulse), atol=1e-14)
        np.testing.assert_allclose(beta, baseline.history(receive), atol=1e-14)
    return room, tag, beta, len(closed[0]), len(receive)


def displaced_fringe(d, mark, beta, preparation):
    """Sum the bra/ket overlaps after the mark, before reading the Ramsey bit.

    Each route acts on a coherent component. The marker is unconditional.
    Its route phase can be discarded only when common to all components.
    """
    if preparation == "vacuum":
        initial = [np.zeros_like(d)]
        density = np.ones((1, 1))
    else:
        initial = [d, -d]
        if preparation == "odd":
            density = np.array([[1, -1], [-1, 1]]) / (-2 * np.expm1(-2 * np.vdot(d, d).real))
        elif preparation == "route_marked":
            density = np.eye(2) / 2
        else:
            raise ValueError(f"Unknown preparation {preparation}")
    answer = 0j
    for i, left in enumerate(initial):
        for j, right in enumerate(initial):
            x, y = left + mark, right + mark
            phase = np.vdot(right - left, mark).imag + np.vdot(y, beta).imag
            # <x|y+beta> with its imaginary part retained.
            diff = y + beta - x
            answer += density[i, j] * np.exp(-np.vdot(diff, diff).real / 2
                                              + 1j * (phase + np.vdot(x, y + beta).imag))
    return answer


def positive_probabilities(score):
    """Conditional X and Y positive-sign probabilities, to the nearest billionth."""
    return [round(10**9 * (1 + value) / 2) for value in (score.real, score.imag)]


def count(label, mean, herald):
    # Separate seeded simulated replicas at each setting, including herald rejection.
    rng = np.random.default_rng(int.from_bytes(sha256(label.encode("ascii")).digest()[:16], "big"))
    incoming = N_HERALD if herald < 1 else N_DIRECT
    admitted = int(rng.binomial(incoming, round(herald * SCORE_ROUNDING) / SCORE_ROUNDING))
    chance = round((1 + mean) / 2 * SCORE_ROUNDING) / SCORE_ROUNDING
    if not 0 <= chance <= 1:
        raise ArithmeticError("Ramsey pointer probability outside [0,1]")
    return [admitted, int(rng.binomial(admitted, chance))]


def wrap(angle):
    return atan2(sin(angle), cos(angle))


def phase_arc(panel):
    """Return the count arc lifted about its observed centre, or None if unresolved."""
    arc = panel["phase_arc"]
    if arc is None:
        return None
    c, r = arc["centre_picorad"] / PICO, arc["radius_picorad"] / PICO
    return c - r, c + r


def fringe_disk(pair):
    """Radius enclosing the true fringe, simultaneous across all binary banks."""
    mean = []
    squares = []
    for n, positive in pair:
        if not n:
            return 0j, 2.0
        mean.append(2 * positive / n - 1)
        radius = sqrt(2 * log(2 * BANK_LIMIT / .01) / n) + 1 / SCORE_ROUNDING
        squares.append(radius**2)
    return complex(*mean), sqrt(sum(squares))


def read_arc(blank, marked):
    """An all-preparations angular interval from four binary banks."""
    angles = []
    radii = []
    for pair in (blank, marked):
        mean, error = fringe_disk(pair)
        length = abs(mean)
        if length <= error:
            return None
        angles.append(atan2(mean.imag, mean.real))
        radii.append(asin(error / length))
    radius = sum(radii)
    if radius >= pi:
        return None
    centre = wrap(angles[1] - angles[0])
    return {"centre_picorad": round(centre * PICO), "radius_picorad": ceil(radius * PICO + 1)}


def acquire_panel(rate, preparation, route, wait, scrambled=False):
    room, tag, beta, mark_duration, receiver_duration = build_room(RATES[rate])
    half_difference = (tag["forward"] - tag["backward"]) / 2
    d = half_difference * room.phase ** (mark_duration + wait + receiver_duration)
    mark = tag[route] * room.phase ** (wait + receiver_duration)
    herald = -np.expm1(-2 * np.vdot(d, d).real) / 2 if preparation == "odd" else 1
    banks = []
    probabilities = {}
    for setting, offset in (("blank", 0 * mark), ("marked", mark)):
        # A fixed local analyser offset cancels across matched appointments.
        score = displaced_fringe(d, offset, beta, preparation) * np.exp(1j * pi / 6)
        if scrambled:
            # A calibrated, unrecorded fair half-turn joins opposite analyser signs.
            score = (score - score) / 2
        probabilities[setting] = positive_probabilities(score)
        label = f"retarded/{rate}/{preparation}/{route}/{wait}/{scrambled}/{setting}"
        banks.append([count(label + suffix, m, herald) for suffix, m in
                      (("/X", float(score.real)), ("/Y", float(score.imag)))])
    return {"launches_per_bank": N_HERALD if preparation == "odd" else N_DIRECT,
            "computed_XY_positive_billionths": probabilities,
            "blank_XY": banks[0], "marked_XY": banks[1], "phase_arc": read_arc(*banks)}


def recurrence(h):
    """Characteristic polynomial from the three local signed gate couplings."""
    room, _, _, _, _ = build_room(h)
    # All measured eigenfrequencies obey z^2 -(2-h^2*k)z+1=0.
    p = np.ones(1)
    for k in room.k:
        p = np.convolve(p, [1, -(2 - float(h)**2 * k), 1])
    return -p[:0:-1]  # weights for the six observations, oldest to newest


def forecast(samples, coefficients):
    ends = np.array(samples).T
    weighted = ends * coefficients
    return [floor(PICO * weighted.min(axis=0).sum()), ceil(PICO * weighted.max(axis=0).sum())]


def mixed_source(conditions):
    """Make a low-visibility field by retaining or erasing the emission-route record.

    Only the original blank X observations set the input mixing probability.
    All four Ramsey banks below are fresh. Each incident copy draws its source
    before the herald is read, and a failed odd herald is recorded and excluded.
    Either source uses exactly the same two emission routes and their common
    displacement, so the receiver keeps one analyser across the mixture.
    """
    def blank_x(preparation):
        n, k = conditions[preparation]["forward/13"]["blank_XY"][0]
        return Fraction(2 * k - n, n)

    tagged_x, odd_x = blank_x("route_marked"), blank_x("odd")
    assert tagged_x > 0 > odd_x
    desired = tagged_x / (tagged_x - odd_x)
    room, tag, triple, launch, duration = build_room(RATES["h1_3"])
    half_difference = (tag["forward"] - tag["backward"]) / 2
    _, _, (_, _, probe), _ = sender.setup()
    single = room.history(sender.spaced(probe, 7))
    herald = -np.expm1(-2 * np.vdot(half_difference, half_difference).real) / 2
    # Account for the rejected odd preparations when booking the incident selector.
    choose = round(float(desired / (desired + (1 - desired) * herald)) * SCORE_ROUNDING)
    fraction = choose * herald / (SCORE_ROUNDING - choose + choose * herald)
    outcomes = {}
    for instrument, beta, steps in (("original_three", triple, duration), ("one_winding", single, 70)):
        d = half_difference * room.phase ** (launch + 13 + steps)
        mark = tag["forward"] * room.phase ** (13 + steps)
        records = []
        inputs = []
        probabilities = {}
        for marked, value in (("blank", 0 * mark), ("marked", mark)):
            scores = [displaced_fringe(d, value, beta, name) * np.exp(1j * pi / 6)
                      for name in ("route_marked", "odd")]
            mean_score = (1 - fraction) * scores[0] + fraction * scores[1]
            probabilities[marked] = positive_probabilities(mean_score)
            pair = []
            for quad in ("real", "imag"):
                label = f"retarded/mixture/{instrument}/{marked}/{quad}"
                seed = int.from_bytes(sha256(label.encode("ascii")).digest()[:16], "big")
                rng = np.random.default_rng(seed)
                odd_incident = int(rng.binomial(N_DIRECT, choose / SCORE_ROUNDING))
                odd_admitted = int(rng.binomial(odd_incident, round(herald * SCORE_ROUNDING) / SCORE_ROUNDING))
                route_marked = N_DIRECT - odd_incident
                hits = []
                for n, score in zip((route_marked, odd_admitted), scores, strict=True):
                    chance = round((1 + getattr(score, quad)) / 2 * SCORE_ROUNDING) / SCORE_ROUNDING
                    hits.append(int(rng.binomial(n, chance)))
                inputs.append([route_marked, odd_incident, odd_admitted, *hits])
                pair.append([route_marked + odd_admitted, sum(hits)])
            records.append(pair)
        arc = read_arc(*records)
        mean, error = fringe_disk(records[0])
        outcomes[instrument] = {"source_counts_in_bank_order": inputs, "blank_XY": records[0],
                                "computed_XY_positive_billionths": probabilities,
                                "marked_XY": records[1], "phase_arc": arc,
                                "blank_visibility_trillionths": [
                                    floor(max(0, abs(mean)-error)*PICO),
                                    ceil(min(1, abs(mean)+error)*PICO)]}
    assert outcomes["original_three"]["phase_arc"] is None
    bounds = phase_arc(outcomes["one_winding"])
    phase = 2 * np.vdot(tag["forward"] * room.phase**(13 + 70), single).imag
    assert 0 < bounds[0] < phase < bounds[1]
    return {"selected_odd_fraction": str(desired), "incident_odd_rate_over_1e14": choose,
            "launches_per_bank": N_DIRECT,
            "count_columns": ["route_marked", "odd_incident", "odd_accepted", "route_marked_positive", "odd_positive"],
            "receivers": outcomes}


def run():
    panels = {}
    held = {}
    for rate, h in RATES.items():
        panels[rate] = {}
        room, tag, beta, _, duration = build_room(h)
        coefficients = recurrence(h)
        for preparation in (("vacuum", "odd", "route_marked") if rate == "h1_3" else ("vacuum",)):
            banks = {}
            for route, waits in (("forward", WAITS), ("backward", (13,))):
                # This upper bound certifies the principal lift throughout this finite protocol.
                assert 2 * np.linalg.norm(tag[route]) * np.linalg.norm(beta) < pi / 2
                for n in waits:
                    panel = acquire_panel(rate, preparation, route, n)
                    phase = 2 * np.vdot(tag[route] * room.phase**(n + duration), beta).imag
                    arc = phase_arc(panel)
                    if arc is not None:
                        assert arc[0] <= phase <= arc[1]
                    banks[f"{route}/{n}"] = panel
            panels[rate][preparation] = banks
        # These forecasts use six measured vacuum transfers and the deposited
        # medium's pole equation. Neither the target fringe nor its Born rate
        # enters the interval. The odd or vacuum receiver checks the seventh.
        vacuum = panels[rate]["vacuum"]
        target = panels[rate].get("odd", vacuum)
        held[rate] = {}
        for n in (6, 13, 20):
            prediction = forecast([phase_arc(vacuum[f"forward/{k}"]) for k in range(n - 6, n)], coefficients)
            observed = phase_arc(target[f"forward/{n}"])
            assert observed is not None
            assert prediction[0] <= PICO * observed[1] and prediction[1] >= PICO * observed[0]
            held[rate][str(n)] = prediction
    mixture = mixed_source(panels["h1_3"])
    scrambled = acquire_panel("h1_3", "odd", "forward", 13, scrambled=True)
    assert scrambled["phase_arc"] is None
    native = phase_arc(panels["h1_3"]["vacuum"]["forward/13"])
    changed = phase_arc(panels["h1_4"]["vacuum"]["forward/13"])
    assert changed[1] < native[0]
    number_banks = 12 + 4 * sum(len(v) for conditions in panels.values() for v in conditions.values())
    assert number_banks <= BANK_LIMIT
    wiring = json.loads(sender.WIRING.read_bytes())
    return {"release": "20261203-electric-seams-v1", "manifest_sha256": wiring["manifestSHA256"],
            "wiring_sha256": sha256(sender.WIRING.read_bytes()).hexdigest(),
            "occupation_receipt_sha256": sha256((occupation.HERE / "readings.json").read_bytes()).hexdigest(),
            "sender": sender.SOURCE, "receiver": sender.METER, "mark_comparisons": 70,
            "receiver_comparisons": 218, "family_confidence_percent": 99,
            "binary_banks": number_banks, "bank_columns": ["accepted", "positive"],
            "panels": panels, "held_predicted_picorad": held,
            "unrecorded_half_turn": scrambled, "low_visibility_source": mixture}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = HERE / "transfer.json"
    acquired = run()
    if args.write:
        output.write_text(json.dumps(acquired, indent=1) + "\n", encoding="utf-8", newline="\n")
    elif acquired != json.loads(output.read_bytes()):
        raise SystemExit("Retarded Ramsey counts or inferred phase arcs differ")
