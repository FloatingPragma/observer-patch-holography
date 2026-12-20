"""Two-frequency duration test from paired electric readings and opposed signs.

No density, link matrix, unrecorded hand state, or clock prediction is read.
Each polarity and ending has a separate inference. See DUAL.md.
"""

from itertools import product
import json

from flint import arb, ctx

from ...unison_reply import packet
from . import far_phase, far_runs, ratio, travel

PAD = 1e-9
SIGNS = (-1, 1)
EXTENDED = 48


def phase_data(p0, p2):
    """Recover the unsigned argument of the complex contrast independently."""
    c = travel.cosine(p0, p2, pad=PAD)
    if c[0] <= 0:
        raise ValueError("this reader covers positive triplet cosines")
    x, y = [arb(lo).union(arb(hi)) + arb(0, PAD) for lo, hi in (p0, p2)]
    square = 2*(x+y)-1
    if not square > 0:
        raise ValueError("unresolved contrast")
    cosine = (x-y)/square.sqrt()
    if not abs(cosine) < 1:
        raise ValueError("unresolved contrast angle")
    lo, hi = travel.angles(c)
    return c, arb(lo).union(arb(hi)), cosine.acos()


def slope(c):
    """dF/dt in radians per nominal period. Increasing in cos(x)."""
    a = (5-arb(5).sqrt())/10
    b = 1-a
    rho = (3+arb(5).sqrt())/2
    return (rho - b*(b+a*c)/(a*a+b*b+2*a*b*c))*arb.pi()/6


def advance(t):
    """Principal triplet lifts in periods. Here |x|<π/2."""
    a = (5-arb(5).sqrt())/10
    x = t*arb.pi()/6
    return x*(3+arb(5).sqrt())/2 + arb.atan2(-(1-a)*x.sin(), a+(1-a)*x.cos())


def integers(z):
    """All integers inside a real ball, plus the nearest on either side."""
    low = int(z.lower().floor().unique_fmpz())
    high = int(z.upper().ceil().unique_fmpz())
    return range(low, high+1)


def infer(stay, trip, gamma):
    """Cover every lift through ±48 periods, including the full six-period window."""
    cs, xs, ps = phase_data(*stay)
    ct, xt, pt = phase_data(*trip)
    slow = travel.lost(cs, ct, 6)
    two_pi = 2*arb.pi()
    rho = (3+arb(5).sqrt())/2
    derivative = slope(arb(min(cs[0], ct[0]))).union(slope(arb(1)))
    if not derivative > 0 or not xs+xt < 6:
        raise ValueError("unexpected derivative or difference interval")
    candidates, retained, aliases, reflected = [], [], [], []
    # Only the difference of winding numbers enters. Each changes the
    # doublet phase by 2πρ, while the projected triplet is unchanged.
    for s, t, u, v in product(SIGNS, repeat=4):
        base = s*xs - t*xt
        expected = advance(s*xs) - advance(t*xt)
        observed = v*pt - u*ps - gamma
        for k in range(-EXTENDED//12, EXTENDED//12+1):
            delta = observed - k*two_pi*rho
            residual = delta - expected
            distances = []
            for n in integers(residual/two_pi):
                error = residual - n*two_pi
                distances.append(abs(error).abs_lower())
                if not error.contains(0):
                    continue
                # Mean value bound for the unwrapped phase difference
                # over the principal lifts, before adding 12k periods.
                possible = (delta - n*two_pi)/derivative
                if not possible.overlaps(base):
                    continue
                d = base.intersection(possible) + 12*k
                if not d.overlaps(arb(0, EXTENDED)):
                    continue
                retained.append(dict(
                    triplet_signs=[s, t], contrast_signs=[u, v],
                    winding=k, branch=n, difference=ratio.bounds(d),
                ))
            gap = min(ratio.bounds(x)[0] for x in distances)
            if k and (base+12*k).overlaps(arb(0, EXTENDED)):
                aliases.append(gap)
            if not k and abs(base) > 3:
                reflected.append(gap)
            if not k:
                candidates.append(dict(
                    triplet_signs=[s, t], contrast_signs=[u, v],
                    difference=ratio.bounds(base), mismatch_floor_rad=gap,
                ))
    merged = travel.merge(row["difference"] for row in retained)
    return dict(
        triplet_only=slow, meter_phase_rad=ratio.bounds(gamma),
        slope_rad_per_period=ratio.bounds(derivative),
        dual=travel.intersect(merged, [[-6, 6]]),
        extended=travel.intersect(merged, [[-EXTENDED, EXTENDED]]),
        reflection_floor_rad=min(reflected) if reflected else None,
        added_winding_floor_rad=min(aliases),
        branches=candidates, retained=retained,
    )


def witness(end, stay, trip, gamma):
    """Find a compatible phase at zero difference. This is not used to bound d."""
    c = (arb.pi()*end/6).cos()
    total = (4+c)/5
    magnitude = ((3+2*c)/5).sqrt()
    lo, hi = stay[0]
    for j in range(1, 256):
        trial = lo + (hi-lo)*j/256
        cosine = (2*trial-total)/magnitude
        if not abs(cosine) < 1:
            continue
        for sign in SIGNS:
            # Certify an explicit dyadic witness, conditional on the meter
            # error allowance. Require all four raw brackets without padding.
            angle = float(sign*cosine.acos().mid())
            valid = True
            for probes, turn in ((stay, arb(0)), (trip, gamma)):
                re = magnitude*(angle+turn).cos()
                for (low, high), p in zip(
                    probes, ((total+re)/2, (total-re)/2), strict=True
                ):
                    valid = valid and low < p < high
            if valid:
                return angle
    raise ValueError("no verified nominal phase on the search grid")


def report():
    # Compare each path with the neutral stay on the two electric meters,
    # then subtract to get the same-q phase difference. Do not use the
    # detector's inferred cut moment or a common rate across polarities.
    _, meters = far_phase.meters()
    raw = far_runs.brackets()
    panels = {}
    with ctx.workprec(128):
        for end, q in product((10, 12), (-1, 0, 1)):
            data, angles = [], []
            for route in (0, 1):
                data.append(tuple(raw[end, route, q, j] for j in (0, 2)))
                close, opening = meters[end, route, q]
                angle = arb(close, PAD)
                if not angle.contains(opening):
                    raise ValueError("electric meters disagree")
                angles.append(angle)
            gamma = angles[1]-angles[0]
            result = infer(*data, gamma)
            result["zero_difference_phase_rad"] = witness(end, *data, gamma)
            panels[f"{end},{q}"] = result
    return dict(
        receipt=packet.digest(far_runs.BOOK), archive=packet.digest(far_runs.DATA),
        settlements=len(far_runs.GROUPS)*far_runs.DEPTH, tolerance=PAD,
        extended_limit=EXTENDED, results=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
