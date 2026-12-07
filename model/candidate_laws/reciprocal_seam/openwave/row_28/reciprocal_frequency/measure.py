"""Compare two-way field frequencies and first-return records at the same two owners."""

import argparse
from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, log, sqrt
from pathlib import Path

from mpmath import iv
import numpy as np

from ....clocks.audit import GAP, SWING, pulse_probabilities
from ....electric import ElectricField, swap_term
from ..central_capacity import measure as cap
from ..free_radar import measure as radar
from ..read_beacon_evidence import unwrap_clicks

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
ARMS = {
    "shared_face": [(cap.CENTRE, 1597151113), (cap.BEACON, 1597150785)],
    "separate_ends": [(cap.CENTRE, 1597151119), (cap.BEACON, 1597151107)],
}
BLOCKS = ((8, 24, 40), (40, 56, 72))
STEPS = 76
COPIES = 2**23
# One pair of local clocks per exposure arm, including the changed remote hand.
ANGULAR_ERROR = asin(
    sqrt(2) * sqrt(log(2 * 3 * 2 * (STEPS + 1) * 2 / 0.01) / (2 * COPIES)) / SWING
)


def preparation(graph, edges, heads, faces):
    # Positive marker at each head's opposite end; negative compensating stock
    # and balanced spectators are assigned on surveyed owners outside both heads.
    plus = list(t[1] for t in heads)
    spare = next(v for v in sorted(graph) if v not in {i for h in heads for i in h})
    plus.append(spare)
    negative = next(
        v for v in sorted(graph) if v not in [*plus, *[h[0] for h in heads]]
    )
    stocks = {u: 4 for u in graph}
    flux = {}
    for u in plus:
        stocks[u] = 1
        q = deque([(u,)])
        visited = {u}
        while q:
            path = q.popleft()
            if path[-1] == negative:
                break
            for p in graph[path[-1]].values():
                if p in graph and p not in visited:
                    visited.add(p)
                    q.append((*path, p))
        assert path[-1] == negative
        for left, right in zip(path, path[1:]):
            a, b = sorted((left, right))
            flux[a, b] = flux.get((a, b), 0) + (1 if left == a else -1)
    stocks[negative] = 5
    field = ElectricField(edges, flux, faces=faces)
    assert all(
        field.divergence().get(u, 0) == cap.CHARGE_THIRDS[s] for u, s in stocks.items()
    )
    return stocks, field


def exchange(stocks, field, head):
    u, v = head
    term = swap_term(stocks[u], stocks[v], field.read(u, v))
    field.apply_term(u, v, term)
    stocks[u], stocks[v] = term.left, term.right


def carrier(trace, start, end):
    # Remove the two other normal-mode contributions using the independently
    # surveyed three-face incidence. The central trace is measured on both taps.
    def mode(j):
        return (
            trace[j - 2]
            + 2 * trace[j]
            + trace[j + 2]
            - Q(8, 3) * (trace[j - 1] + trace[j + 1])
            + (Q(16, 9) - Q(2, 81)) * trace[j]
        )

    estimates = set()
    for j in range(start, end):
        z = mode(j)
        if z:
            estimates.add((mode(j - 1) + mode(j + 1)) / z)
    assert estimates == {Q(4, 3)}
    return str(estimates.pop())


def interrogation(graph, edges, faces, heads, wait):
    blank_stocks, blank = preparation(graph, edges, heads, faces)
    stocks, incident = preparation(graph, edges, heads, faces)
    echo_stocks, echo = preparation(graph, edges, heads, faces)
    assert blank_stocks == stocks == echo_stocks
    exchange(stocks, incident, heads[0])
    exchange(echo_stocks, echo, heads[0])
    first = returned = None
    out = [[], []]
    back = [[], []]
    for j in range(STEPS):
        if first is not None and j == first + wait:
            exchange(echo_stocks, echo, heads[1])
        saved = [[f.read(*head) for head in heads] for f in (blank, incident, echo)]
        for f in (blank, incident, echo):
            f.step()
        inc = [
            [f.read(*head) - saved[a][b] for b, head in enumerate(heads)]
            for a, f in enumerate((blank, incident, echo))
        ]
        for b in range(2):
            out[b].append(inc[1][b] - inc[0][b])
            back[b].append(inc[2][b] - inc[1][b])
        if first is None and out[1][-1]:
            first = j + 1
        if returned is None and back[0][-1]:
            returned = j + 1
    assert first and returned and returned == 2 * first + wait
    # Every one of the fitted and held spectral windows begins after its launch.
    fits = []
    for a, b, c in BLOCKS:
        fits.append([[carrier(v, a, b) for v in out], [carrier(v, b, c) for v in back]])
    return (
        dict(
            first_remote=first,
            reply_booking=first + wait,
            first_central_return=returned,
            remote_first_increment=str(out[1][first - 1]),
            central_first_increment=str(back[0][returned - 1]),
            spectral_translation_sums=fits,
            first_eight_outgoing=[[str(x) for x in v[:8]] for v in out],
            first_ten_reply=[[str(x) for x in v[:10]] for v in back],
        ),
        out,
        back,
    )


def pulse_train(graph, edges, faces, heads, templates, launches):
    fit, out, back = templates
    lag = fit["first_remote"]
    _, park = preparation(graph, edges, heads, faces)
    stocks, field = preparation(graph, edges, heads, faces)
    # Each end subtracts its OWN previous signals using separately frozen impulse
    # templates. Only observer 0 sees the source bookings; the beacon replies on
    # its currently observed nonzero residual (including its actual sign).
    sent = []
    heard = []
    returned = []
    acknowledged = []
    for t in range(61):
        if t in launches:
            exchange(stocks, field, heads[0])
            sent.append((t, 1 if len(sent) % 2 == 0 else -1))
        if heard and heard[-1][0] == t:
            sign = heard[-1][1]
            exchange(stocks, field, heads[1])
            acknowledged.append((t, sign))
        before = [field.read(*h) - park.read(*h) for h in heads]
        field.step()
        park.step()
        received = [
            field.read(*h) - park.read(*h) - p
            for h, p in zip(heads, before, strict=True)
        ]
        remote_residual = (
            received[1]
            - sum(sign * out[1][t - (event - lag)] for event, sign in heard)
            - sum(sign * back[1][t - emit + lag] for emit, sign in acknowledged)
        )
        if remote_residual:
            mark = remote_residual / out[1][lag - 1]
            assert mark in (-1, 1)
            heard.append((t + 1, int(mark)))
        central_residual = (
            received[0]
            - sum(sg * out[0][t - event] for event, sg in sent)
            - sum(sg * back[0][t - (event - 2 * lag)] for event, sg in returned)
        )
        if central_residual:
            mark = central_residual / back[0][2 * lag - 1]
            assert mark in (-1, 1)
            returned.append((t + 1, int(mark)))
    assert heard == [(t + lag, sign) for t, sign in sent] and heard == acknowledged
    assert returned == [(t + 2 * lag, sign) for t, sign in sent]
    return dict(
        central_launches=sent, beacon_detections=heard, central_receipts=returned
    )


def hands(rng, duty):
    counts = []
    phase = []
    for offset, gain in ((0.72, 1), (1.81, duty)):
        probs = pulse_probabilities(offset + gain * np.arange(STEPS + 1), GAP)
        banks = rng.binomial(COPIES, probs)
        p = unwrap_clicks(banks, COPIES)
        assert all(0 < x - y < np.pi - 2 * ANGULAR_ERROR for x, y in zip(p[1:], p))
        counts.append(banks.tolist())
        phase.append(p)
    return counts, phase


def duration(hand, i, j):
    v = iv.mpf(str(hand[j] - hand[i]))
    e = iv.mpf(str(2 * ANGULAR_ERROR + 1e-12))
    return v + iv.mpf([-1, 1]) * e


def frequencies(phase, records):
    home, other = phase
    width = duration(home, 0, records["first_central_return"]) / 2
    output = []
    quotient = []
    for a, b, c in BLOCKS:
        incoming = duration(home, a, b) / duration(other, a, b)
        returning = duration(other, b, c) / duration(home, b, c)
        ratio = incoming / returning
        output.append(
            dict(
                outbound_received_over_emitted=radar.bounds(incoming),
                inbound_received_over_emitted=radar.bounds(returning),
                reciprocal_spectral_quotient=radar.bounds(ratio),
            )
        )
        quotient.append(ratio)
    return dict(half_echo=radar.bounds(width), epochs=output), width, quotient


def cosh(x):
    return (iv.exp(x) + iv.exp(-x)) / 2


def limit(near, far, ratio):
    assert far.a > near.b and ratio.a < 1 < ratio.b

    def excluded(n):
        h = iv.mpf(n) / 100000
        prediction = (cosh(h * far.a) / cosh(h * near.b)) ** 2
        return prediction.a > ratio.b

    lo, hi = 0, 100
    while not excluded(hi):
        hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if excluded(m):
            hi = m
        else:
            lo = m
    return hi / 100000


def controls():
    # Two radar half-arms x=1,2, rate H=log(2), two *different* velocities.
    gain = Q(7, 5)
    short, long = Q(5, 4), Q(17, 8)
    moving = [Q(1, 2), Q(2)]
    transfers = [
        (gain * s * d, d / (gain * s))
        for s, d in zip((short, long), moving, strict=True)
    ]
    double = (transfers[1][0] / transfers[1][1]) / (transfers[0][0] / transfers[0][1])
    assert double == Q(289, 100)
    # Flat transverse motion in the long arm. gamma = 17/10 makes the
    # outward/inward quotient gamma², so the same double ratio is returned.
    # This smooth clock change fixes every integer sample. Its derivatives
    # at the first short and long reflections are 1 and 5/4. A global
    # derivative bound 1-(1/4)*(1+1/8)>0 keeps the clock monotone.
    assert 1 - Q(1, 4) * (1 + Q(1, 8)) > 0
    return dict(
        finite_sampling_control=dict(
            fixed_sample_appointments=list(range(STEPS + 1)),
            first_reflection_gains=["1", "5/4"],
            instantaneous_quotient_ratio="25/16",
            derivative_lower_bound="23/32",
        ),
        curvature_rate="log 2",
        halfarms=[1, 2],
        unknown_constant_remote_gain=str(gain),
        radial_doppler_factors=list(map(str, moving)),
        transfers=[list(map(str, t)) for t in transfers],
        ratio=str(double),
        flat_transverse_control_gamma="17/10",
        flat_transverse_speed_squared=str(1 - Q(100, 289)),
    )


def run(archive):
    sample = json.loads(cap.RAW.read_bytes())
    if archive:
        assert sample == json.loads(json.dumps(cap.marked.clock.m.aperture(archive)))
    graph, edges, faces, _, _, _, _ = cap.survey(sample)
    rng = np.random.default_rng(2026120828)
    panels = {}
    spectra = {}
    half = {}
    for name, heads in ARMS.items():
        templates = interrogation(graph, edges, faces, heads, 0)
        record = templates[0]
        train = pulse_train(graph, edges, faces, heads, templates, [0, 23, 49])
        skipped = pulse_train(graph, edges, faces, heads, templates, [0, 49])
        counts, phases = hands(rng, 1)
        observed, width, quotient = frequencies(phases, record)
        held = [
            radar.bounds(duration(phases[0], s[0], r[0]) / 2)
            for s, r in zip(
                train["central_launches"], train["central_receipts"], strict=True
            )
        ]
        assert max(x[0] for x in held) < min(x[1] for x in held)
        panels[name] = dict(
            heads=heads,
            signal=record,
            clock_clicks=counts,
            train=train,
            omitted_mark=skipped,
            held_half_echoes=held,
            **observed,
        )
        spectra[name] = quotient
        half[name] = width
    near, far = ARMS
    delay, _, _ = interrogation(graph, edges, faces, ARMS[near], 1)
    assert (
        panels[near]["signal"]["first_central_return"] == 2
        and panels[far]["signal"]["first_central_return"] == 6
    )
    assert delay["first_central_return"] == 3
    old = panels[far]["signal"]
    counts, phases = hands(rng, 0.5)
    changed, _, biased = frequencies(phases, old)
    nominal = [f / n for f, n in zip(spectra[far], spectra[near], strict=True)]
    bias = [f / n for f, n in zip(biased, spectra[near], strict=True)]
    assert all(q.a < 4 < q.b and q.a > 3.9 for q in bias)
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        enrolled_readings_sha256=sha256(cap.RAW.read_bytes()).hexdigest(),
        shots_per_quadrature=COPIES,
        joint_coverage=0.99,
        independent_panels=3,
        epsilon_radians=ANGULAR_ERROR,
        windows=BLOCKS,
        arms=panels,
        long_over_short=[radar.bounds(q) for q in nominal],
        first_excluded_grid_rate_per_central_radian=[
            limit(half[near], half[far], r) for r in nominal
        ],
        finite_window_allowance=dict(
            log_error_per_direction="0.001",
            first_excluded_grid_rate_per_central_radian=[
                limit(half[near], half[far], r * iv.mpf([1, iv.exp(iv.mpf("0.004")).b]))
                for r in nominal
            ],
        ),
        measured_quotient_epoch_drift={
            name: radar.bounds(q[1] / q[0]) for name, q in spectra.items()
        },
        changed_remote_hand=dict(
            duty=0.5,
            clock_clicks=counts,
            observed=changed,
            long_over_short=[radar.bounds(q) for q in bias],
        ),
        delayed_publication=delay,
        analytic_controls=controls(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--write", action="store_true")
    a = p.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    text = json.dumps(run(a.archive), indent=2) + "\n"
    if a.write:
        OUT.write_text(text)
    else:
        assert OUT.read_text() == text
    print(
        "Verified both reciprocal spectra, first returns, two held clock windows and native controls."
    )
