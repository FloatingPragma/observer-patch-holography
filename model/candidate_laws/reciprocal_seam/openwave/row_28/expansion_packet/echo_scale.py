"""Proper-clock echo controls for an observer's cosmological expansion rate."""

import json
from fractions import Fraction

from mpmath import mp


def sci(x):
    return mp.nstr(x, 24)


def rate(launch, received, returned_over_emitted):
    if not (received > launch and returned_over_emitted > 0):
        raise ValueError('A timed flight and a positive identified frequency ratio are required')
    return -mp.log(returned_over_emitted)/(received-launch)


def predict(rate, first, launch):
    """Prompt comoving vacuum holdout on the selected clock. First range is a nuisance."""
    s0, r0 = first
    if rate == 0:
        return launch + r0-s0, mp.mpf(1)
    k = mp.exp(-rate*s0)*(-mp.expm1(-rate*(r0-s0)))
    w = k*mp.exp(rate*launch)
    if w >= 1:
        return None  # horizon on the stipulated branch, not a missing appointment
    return launch-mp.log1p(-w)/rate, 1-w


def audit():
    with mp.workdps(140):
        h = mp.log(2)
        emit = [Fraction(0), Fraction(1,4), Fraction(1,2), Fraction(5,8)]
        duration = Fraction(1,4)
        x = lambda p: mp.mpf(p.numerator)/p.denominator

        # Flat bench, one constant prompt flight, nonlinear readout g of the same clock.
        # Spectral readings are phase derivatives, so this changes them too.
        g = lambda p: -mp.log1p(-x(p))/h
        derivative = lambda p: 1/(h*(1-x(p)))
        warped = [(g(s),g(s+duration),derivative(s)/derivative(s+duration)) for s in emit]

        # Independently integrate the positive-scale light path. The integral is
        # constant at this calibrated radius. Derive the return wavelength via
        # independent reading of the emission/reception scale ratio.
        target = x(duration)/h
        positive = []
        for s, _, _ in warped:
            f = lambda r: mp.quad(lambda t: mp.exp(-h*t), [s,r]) - target
            r = mp.findroot(f, (s,s+mp.mpf('0.6')))
            positive.append((s,r,mp.exp(h*s)/mp.exp(h*r)))
        equal = lambda a,b: mp.almosteq(a,b,rel_eps=mp.mpf('1e-126'),abs_eps=mp.mpf('1e-126'))
        if not all(equal(a,b) for row,col in zip(warped,positive,strict=True) for a,b in zip(row,col,strict=True)):
            raise ArithmeticError('Independent positive and retimed flat controls differ')
        inferred = rate(*positive[0])
        if not equal(inferred,h):
            raise ArithmeticError('First echo does not recover the hidden input rate')
        for s,r,q in positive[1:]:
            held = predict(inferred, positive[0][:2],s)
            if not all(equal(a,b) for a,b in zip(held,(r,q),strict=True)):
                raise ArithmeticError('Held echo or carrier disagrees')
        flat = [(x(s),x(s+duration),mp.mpf(1)) for s in emit]
        if not all(rate(*row)==0 for row in flat):
            raise ArithmeticError('Flat reference misclassified')
        hp = mp.sqrt(4*mp.pi/(20*mp.mpf(4)**202*mp.mpf('1.6309682414')))
        def pack(data):
            return [{'launch':sci(s),'return':sci(r),'receive_over_send_frequency':sci(q)} for s,r,q in data]
        return {'purpose':'Supplied comparison controls only. No native proper-time or expansion claim.',
                'positive_control_rate_per_clock_unit':sci(h), 'held_after_first':3,
                'positive_prompt':pack(positive), 'flat_prompt':pack(flat), 'flat_plus_nonlinear_clock':pack(warped),
                'native_level202_target_H_times_planck_time':sci(hp),
                'target_fractional_echo_frequency_loss_for_24_planck_times':sci(-mp.expm1(-24*hp))}


if __name__ == '__main__':
    print(json.dumps(audit(),sort_keys=True,indent=2))
