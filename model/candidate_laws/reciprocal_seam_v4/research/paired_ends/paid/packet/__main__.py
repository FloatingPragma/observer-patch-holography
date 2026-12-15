"""Sample paid transfers, including rejected output branches and matched blanks."""

import argparse
import json

import numpy as np

from ... import guide
from .. import detector, spatial
from . import bank as b, pointer, reader, rotation

CONTROLS = dict(ordinary={}, slower=dict(speed=.75*b.SLOPE), reflected=dict(handed=-1),
                weaker=dict(strength=.75))


def price_signs(signal, angle, fee=b.OFFSET):
    """Trace the characteristic functions over all six charged and neutral outputs."""
    entries = signal.bill(angle, fee=fee)
    result = np.zeros((2, 3, len(b.HARMONICS)), complex)
    combined = np.zeros(len(b.HARMONICS), complex)
    probs = np.zeros(3)
    for divisor in (4, 8):
        plus, minus = [np.sum(signal.spectrum(flag)*np.exp(
            1j*b.HARMONICS[:, None, None]*signal.energy/divisor), axis=(1, 2))
            for flag in (True, False)]
        unit = np.ones_like(plus)
        for row in entries:
            i, j = row["seats"]
            sign, prob = row["sign"], row["prob"]
            if sign:
                change = plus if sign == 1 else minus
                offset = np.exp(1j*sign*fee*b.HARMONICS/divisor)
                left, right = change*offset, change*offset.conj()
            else:
                left = plus*minus if i else unit
                right = plus*minus if j == 3 else unit
            if divisor == 4:
                probs[sign] += prob
                result[:, sign] += prob*np.stack((left, right))
            else:
                combined += prob*left*right
    return probs, (1+result.imag/probs[None, :, None])/2, (1+combined.imag)/2


def draw(rng, probability, acceptance=1.):
    probability = np.asarray(probability)
    if not np.all((probability >= -1e-10) & (probability <= 1+1e-10)):
        raise ValueError("Invalid receiver rates")
    admitted = rng.binomial(detector.TRIALS, acceptance, size=probability.shape)
    hits = rng.binomial(admitted, np.clip(probability, 0., 1.))
    return np.stack((admitted, hits), axis=-1)


def source(rng, signal, angle=2*guide.RATE, *, width=None):
    p, local, joint = price_signs(signal, angle)
    controls = {}
    if width is not None:
        single = pointer.calibration(b.HARMONICS*width/4)
        double = pointer.calibration(b.HARMONICS*width/8)**2
        controls = dict(single=draw(rng, (1+single)/2), double=draw(rng, (1+double)/2))
        local = .5+single*(local-.5)
        joint = .5+double*(joint-.5)
    return dict(**controls, flags=rng.multinomial(detector.TRIALS, p),
                local=draw(rng, local, p[None, :, None]),
                total=draw(rng, joint))


def receive(rng, extra, n, side, width, **options):
    if width is None:
        aim, joint, amplitudes = b.flight(n, side, **options)
        rates = abs(amplitudes)**2
    else:
        aim, joint, rates = pointer.flight(n, side, width, **options)
    p = b.bank(n, b.FLIGHT, **options).transfer[0, 1]
    incoming = draw(rng, aim, p)
    blank = draw(rng, np.full_like(aim, .5), p)
    # On a fresh delivery expose only the X positive, first-chirality
    # arrival mode. A vacancy in the mode gives the idle comparison.
    charge = guide.CHARGE_THIRDS[5]
    field = np.array([1., -1.])
    shifts = ((field+charge)**2-field**2)/guide.PHASE_DENOMINATOR
    exposed = np.array([.5, aim[1, 0, 0]])[:, None]
    cut = draw(rng, .5+exposed*np.sin(shifts)/2, p)
    singles = draw(rng, .5+side*rates, p)
    turns = draw(extra, rotation.compare(n, side, aim, options), p)
    return dict(loaded=incoming, blank=blank, cut=cut, joint=draw(rng, joint, p*p),
                singles=singles, idle=draw(rng, np.full((2, 2), .5), p), turns=turns)


def replay(width=None):
    rng = np.random.default_rng(b.SEED+int(width is not None))
    extra = np.random.default_rng(b.SEED+2)
    summary, records = [], []
    for n in (8, 10):
        duration = 8*2**n
        neutral = draw(rng, spatial.colour(np.pi/(4*duration), duration//2))
        for law, options in CONTROLS.items():
            prices = [source(rng, b.bank(n, k, **options), width=width) for k in b.PITCHES]
            half = source(rng, b.bank(n, b.PITCHES[0], **options), guide.RATE, width=width)
            held = b.bank(n, b.FLIGHT, **options)
            delivery = source(extra, held, width=width)
            # Separate copies carry an uncompensated field segment on the transfer.
            field = sum(row["prob"]*row["field"] for row in
                        held.bill(2*guide.RATE, field=guide.FIELD))
            segment = draw(extra, field/guide.FIELD)
            for side in (1, -1):
                data = dict(n=n, side=side, neutral=neutral, prices=prices, half=half,
                            width=width, delivery=delivery, segment=segment,
                            flight=receive(rng, extra, n, side, width, **options))
                records.append(dict(law=law, **data))
                summary.append(dict(n=n, side=side, law=law, **reader.infer(data)))
    return summary, records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    parser.add_argument("--source", choices=("pointer", "ideal", "sharp"), default="pointer")
    args = parser.parse_args()
    reports, records = replay(dict(pointer=1., ideal=None, sharp=1/1024)[args.source])
    print(json.dumps(dict(summary=reports, records=records) if args.raw else reports,
                     default=lambda x: x.tolist(), indent=2))
