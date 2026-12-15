"""Read the finite-end line from a sharp transfer and weigh its two visits."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import neutral_seats, source_push as push

m = push.m
WIDTH = 64
REPEATS = 20


def visits(f, layers):
    _, full = m.flight(f, -3-f, layers)
    _, half = m.flight(f, -3-f, layers[:1])
    return half(0, 1)[1:9, 1:9], full(0, 1)[1:9, 1:9]


def chords(z):
    """Check a numerical singular system and return the chords in decreasing order."""
    a, s, b = np.linalg.svd(z)
    eye = np.eye(len(z))
    errors = [np.linalg.norm(z-(a*s) @ b), np.linalg.norm(a.conj().T @ a-eye),
              np.linalg.norm(b @ b.conj().T-eye)]
    if max(errors) > 1e-10:
        raise ValueError("Unresolved chord decomposition")
    return s


def filter_check(sweep, d):
    """Bound the nearest and next chord, including the two electric waits."""
    s = chords(np.eye(8)-np.exp(-2j*d)*sweep)
    if not (s[-1] < .0041 and s[-2] > .141):
        raise ValueError("Unresolved frequency")
    return np.round(s[-2:], 8).tolist()


def full_sector(f, neutral=True):
    """Pay every link. Subtract the mean of the two sharp transferred waits."""
    fields = m.preparation(f, -3-f)[1]
    prices = np.array([sum(e*e for e in fields[1+i]) for i, _ in neutral_seats.WORDS])
    idle = np.exp(-1j*(prices-prices.mean())/m.PHASE_DENOMINATOR)
    u = np.eye(len(prices), dtype=complex)
    for parity in (0, 1):
        u *= idle[:, None]
        for j in range(parity, 7, 2):
            dest, stay, hop = neutral_seats.turn(f, j, neutral)
            u = stay*u+(hop*u)[dest]
    return u


def observe(half, sweep, d):
    """Keep both initial signs, both terminal signs and every missed return."""
    weights = np.ones(1)
    for _ in range(REPEATS):
        weights = np.convolve(weights, np.full(WIDTH, 1/WIDTH))
    first = np.array([1., -1.])
    v = np.zeros((8, 2), complex)
    v[0] = first/2
    rates = np.zeros((3, 8, 2))
    for n, weight in enumerate(weights):
        for stop, states in enumerate((v, half @ v, sweep @ v)):
            for j, phase in enumerate((1, -1j)):
                pulse = phase*np.exp(-2j*d*(n+stop//2))
                # The packed amplitudes are both 1/2. Misses have zero score.
                plus = abs(.5+pulse*states)**2/2
                minus = abs(.5-pulse*states)**2/2
                rates[stop, :, j] += weight*(1+(plus-minus) @ first)/2
        v = sweep @ v
    return rates.round(11).tolist()


def meter(bank, g, d):
    """Use only the binary rates, measured contact gain and signed half-price."""
    p = np.array(bank)
    if p.shape != (3, 8, 2) or not np.all((0 <= p) & (p <= 1)):
        raise ValueError("Invalid charge reports")
    v = (2*p-1) @ np.array([1, 1j])
    norm = np.linalg.norm(v, axis=1)
    if min(norm) < .25 or np.ptp(norm) > 5e-8:
        raise ValueError("Lost transfer line")
    v /= norm[:, None]
    overlap = np.vdot(v[0], v[2])
    if abs(overlap) < .999999 or abs(np.angle(overlap)) > .005:
        raise ValueError("Unresolved sweep phase")
    stops = []
    for i, a in enumerate(v[:2]):
        charge = abs(a)**2
        odd = abs(np.diff(a)[i::2])**2/2
        electric = d*(sum(charge[1::2])-sum(charge[::2]))
        stops.append(dict(outer=round(float(sum(charge[1::2])), 11),
                          odd=np.round(odd, 11).tolist(),
                          response=round(float(electric+2*g*sum(odd)), 11)))
    price = sum(s["response"] for s in stops)/2
    phase = -np.angle(overlap)/2
    return dict(stops=stops, minimum_contrast=round(float(min(norm)), 9),
                duration=round(price, 10), clock=round(float(phase), 10))


def read(mounted=False):
    data = Path(push.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    layers = m.visits(m.waves.wiring(mounted))
    assert layers == receipt["visits"] and receipt["manifest_sha256"] == m.step.PIN
    panels = []
    for row in receipt["panels"]:
        obs = push.estimate(row["blank"], row["readings"])
        g = float(np.mean(obs["gain"]))
        d = float(g*np.mean(obs["tilt"]))
        half, sweep = visits(row["field"], layers)
        bare = filter_check(sweep, d)
        all_lines = chords(np.eye(280)-full_sector(row["field"]))
        if not (all_lines[-1] < .0041 and all_lines[-2] > .021):
            raise ValueError("Unresolved neutral alternatives")
        rates = observe(half, sweep, d)
        panels.append(dict(field=row["field"], gain=g, half_price=d, chords=bare,
                           three_uppers=np.round(all_lines[-2:], 8).tolist(),
                           rates=rates, measured=meter(rates, g, d)))
    return dict(manifest_sha256=m.step.PIN, charge_sha256=sha256(data).hexdigest(),
                panels=panels, width=WIDTH, delay_sums=REPEATS, electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
