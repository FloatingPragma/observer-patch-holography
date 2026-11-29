"""Reciprocal frequency comparisons between clocks started by local packet records."""

from math import sqrt
import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta
from common import result
from radar import network, receiver
from model.candidate_laws.mamenas_visser import candidate as law

TRAINS = 2**17
BANK = 2**22
LENGTHS = (32, 128)
X, Y, Z = np.eye(3)


def preparation(material, load):
    v = (X + (Y if material == "xy" else Z)) / sqrt(2)
    return np.outer(v, v), np.diag([1 - load, 0, load])


def ticks(edge, material, load, rng):
    d, b = preparation(material, load)
    p = float((1 - np.trace(d @ b)) / 2)
    # The clock stock is pure. Its self-SWAP sign is plus. Each AB decision
    # rotates both continuing stocks by the same rotation, preserving the overlap.
    r = law.seam_kraus(edge, np.sqrt(2))[0][:3, :3].real
    w = Rotation.from_matrix(r).as_rotvec()
    n = w / np.linalg.norm(w)
    pointer = np.cross(n, X)
    if np.linalg.norm(pointer) < 1e-8:
        pointer = np.cross(n, Y)
    pointer /= np.linalg.norm(pointer)
    spin_given_tick = float(1 - (pointer @ r @ pointer) ** 2)
    for j in range(9):
        np.testing.assert_allclose((1 - np.trace(d @ b)) / 2, p, atol=5e-15, rtol=0)
        d, b = r @ d @ r.T, r @ b @ r.T
    true_ticks = int(rng.binomial(BANK, p))
    spin_hits = int(rng.binomial(true_ticks, spin_given_tick))
    alpha = 0.01 / 8
    ci = [
        beta.ppf(alpha / 2, spin_hits, BANK - spin_hits + 1) / spin_given_tick,
        beta.ppf(1 - alpha / 2, spin_hits + 1, BANK - spin_hits) / spin_given_tick,
    ]
    return p, dict(
        bookings=BANK,
        recorded_ticks=true_ticks,
        independent_spin_hits=spin_hits,
        spin_click_given_tick=spin_given_tick,
        spin_tick_rate_99=ci,
    )


def gate(k, sender, receiver_p, rng):
    # Marginalize independent Poisson visits. The receiver counts ticks during
    # the ACK wait, the K sender ticks, and the STOP wait. No timeout or censor.
    wait = rng.negative_binomial(2, 0.5 / (0.5 + receiver_p), size=TRAINS)
    count = rng.negative_binomial(k, sender / (sender + receiver_p), size=TRAINS) + wait
    return dict(
        sender_ticks=k,
        total_receiver_ticks=int(count.sum()),
        receiver_ticks_squared=int(count @ count),
    )


def raw_gate(k, sender, receiver_p, rng):
    """One appointment at a time, recording only information accessible at each end."""
    sample = []
    totals = []
    for train in range(384):
        stage, ticks, out = "ack", 0, 0
        while stage != "done":
            kind = int(rng.integers(3))  # clock A, clock B, or gateway
            if kind == 1:
                yes = rng.random() < receiver_p
                out += int(yes)
                if train == 0 and yes:
                    sample.append("receiver tick")
            elif kind == 0 and stage == "count" and rng.random() < sender:
                ticks += 1
                if ticks == k:
                    stage = "stop"
            elif kind == 2 and stage in ("ack", "stop") and rng.random() < 0.5:
                if train == 0:
                    sample.append(stage)
                stage = "count" if stage == "ack" else "done"
        totals.append(out)
    return dict(trains=len(totals), sum_ticks=sum(totals), first_record=sample)


def run():
    rng = np.random.default_rng(270044)
    stations, edges, clocks = network()
    a, b = stations[:2]
    assert edges[a, b] == edges[b, a]
    receiver(
        edges[a, b]
    )  # Native aligned/orthogonal gateway calibration from the six-level law.
    panels = []
    for load in (0.0, 0.25):
        for material in ("xy", "xz"):
            pa, ca = ticks(clocks[a], material, load, rng)
            pb, cb = ticks(clocks[b], material, 0, rng)
            assert 0.2 <= min(pa, pb) and max(pa, pb) <= 0.4
            routes = []
            for direction, ps, pr in (("A to B", pa, pb), ("B to A", pb, pa)):
                lengths = [gate(k, ps, pr, rng) for k in LENGTHS]
                estimate = (
                    lengths[1]["total_receiver_ticks"]
                    - lengths[0]["total_receiver_ticks"]
                ) / (TRAINS * 96)
                # Independent trains, exact variances of the two negative binomials.
                # Use the same conservative width throughout the parameter rectangle.
                max_variance = sum(6 * k + 2 * 0.8 * 1.8 for k in LENGTHS)
                width = sqrt(max_variance / (TRAINS * (0.01 / 8))) / 96
                band = [estimate - width, estimate + width]
                assert band[0] <= pr / ps <= band[1]
                routes.append(
                    dict(
                        route=direction,
                        gates=lengths,
                        measured_receiver_per_emitter=estimate,
                        receiver_per_emitter_99=band,
                        analytic_receiver_per_emitter=pr / ps,
                    )
                )
            raw = raw_gate(8, pa, pb, rng)
            expected = 8 * pb / pa + 2 * pb / 0.5
            variance = 8 * pb / pa * (1 + pb / pa) + 2 * pb / 0.5 * (1 + pb / 0.5)
            assert abs(raw["sum_ticks"] / raw["trains"] - expected) <= 6 * sqrt(
                variance / raw["trains"]
            )
            panels.append(
                dict(
                    source_z_probability=load,
                    hand=material,
                    calibrated_tick_rates=[pa, pb],
                    port_banks=[ca, cb],
                    gated=routes,
                    appointment_level_control=raw,
                )
            )
    return dict(
        seed=270044,
        trains_per_gate=TRAINS,
        stations=[a, b],
        internal_seams=[clocks[a], clocks[b]],
        native_gateway=edges[a, b],
        allowed_rate_rectangle=[0.2, 0.4],
        arms=panels,
    )


if __name__ == "__main__":
    result("clock-transfer", run())
