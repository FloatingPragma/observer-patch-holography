"""Book one fresh primary service halfway through a two-exposure ring release."""

import argparse
import json
from collections import defaultdict
from fractions import Fraction as Q
from math import factorial

from tools.strict_json import load as read_json
from ....electric import CHARGE_THIRDS, repair_terms
from ...receipts import matches
from . import after_contact as flight


RECEIPT = flight.HERE / "live-repair.json"
HALF = Q(1, 8)
EDGE, RIGHT = 5, 0


def norm2(pair):
    a, b = pair
    return a*a + b*b


def exchange_numerator(wave):
    """Pointer-transported real exchange on the serviced edge, in the product sector."""
    weight = 0
    for (lift, vacancy), (a, b) in wave.items():
        if lift % flight.SIZE == EDGE:
            c, d = wave.get((lift+1, vacancy), (0, 0))
            weight += 2*(a*c+b*d)
    return weight


def service(wave, tag, launch):
    """Split by visible work collar, keeping the weak-write amplitudes coherent."""
    quiet = {}
    converted = defaultdict(dict)
    coins_and_flux = defaultdict(int)
    for (lift, vacancy), pair in wave.items():
        if not any(pair):
            continue
        at = lift % flight.SIZE
        left, right = (tag if j == at else 0 if j == vacancy else 4 for j in (EDGE, RIGHT))
        before = flight.pointer(lift, EDGE, tag) - flight.pointer(launch, EDGE, tag)
        writes = repair_terms(left, right, before)
        if {left, right} != {0, 6}:
            flight.require(len(writes) == 1 and writes[0].collar is None and
                           (writes[0].left, writes[0].right, writes[0].flux, writes[0].amplitude)
                           == (left, right, before, 1), "Quiet branch moved its tag")
            quiet[lift, vacancy] = tuple(2*v for v in pair)
            continue

        contrast = flight.load(left)-flight.load(right)
        expected = {(coin,contrast) for coin in (0,1)}
        flight.require(tag == 6 and len(writes) == 4 and {w.collar for w in writes} == expected,
                       "Strict service lost a coin or its oriented contrast")
        for w in writes:
            flight.require({w.left, w.right} == {4, 5} and CHARGE_THIRDS[w.left]+CHARGE_THIRDS[w.right]
                           == CHARGE_THIRDS[left]+CHARGE_THIRDS[right], "Wrong charged product")
            new_at = EDGE if w.left == 5 else RIGHT
            new_lift = lift if at == new_at else lift + (1 if at == EDGE else -1)
            for j in range(flight.SIZE):
                change = flight.pointer(new_lift, j, 5) - flight.pointer(lift, j, tag)
                flight.require(change == (w.flux - before if j == EDGE else 0), "Misidentified flux sector")
            sign = int(2*w.amplitude)
            flight.require(2*w.amplitude == sign and abs(sign) == 1, "Unexpected weak-write amplitude")
            dest = (new_lift, -1)
            branch = converted[w.collar]
            flight.require(dest not in branch, "Input orientations lost their orthogonal record")
            branch[dest] = tuple(sign*v for v in pair)
            coins_and_flux[w.collar + (w.flux-before,)] += norm2(pair)

    before_norm = sum(map(norm2, wave.values()))
    after_norm = sum(map(norm2, quiet.values())) + sum(sum(map(norm2, branch.values()))
                                                       for branch in converted.values())
    flight.require(4*before_norm == after_norm, "Service lost probability")
    return quiet, converted, coins_and_flux


def tail(tag, vacancy, gain):
    bound = 2 + (abs(2*gain*(flight.load(tag)-1) - Q(1,2)) if vacancy >= 0 else 0)
    return (HALF*bound)**(flight.ORDER+1)/factorial(flight.ORDER+1)


def propagate(tag, launch, vacancy, gain, native):
    first, d1 = flight.advance({(launch,vacancy):(1,0)}, tag, gain, HALF, native=native)
    quiet, converted, coins = service(first, tag, launch)
    survivor, d2 = flight.advance(quiet, tag, gain, HALF, native=native)
    denominator = (2*d1*d2)**2

    def positions(wave):
        readings = [0]*flight.SIZE
        for (lift, _), v in wave.items():
            readings[lift%flight.SIZE] += norm2(v)
        return [Q(v, denominator) for v in readings]

    original = positions(survivor)
    product = [Q(0)]*flight.SIZE
    exchange = [Q(0), Q(0)]
    for branch in converted.values():
        outgoing, d = flight.advance(branch, 5, gain, HALF, native=native)
        flight.require(d == d2, "Inconsistent wave denominator")
        product = [a+b for a,b in zip(product, positions(outgoing), strict=True)]
        exchange[0] += Q(exchange_numerator(branch), 4*d1*d1)
        exchange[1] += Q(exchange_numerator(outgoing), denominator)
    eps = tail(tag, vacancy, gain)
    # Both original and product sectors have norm error <= eps per half.
    # The fresh service is an isometry, even on inputs entangled with the flux.
    envelope = eps+(1+eps)*eps
    error = envelope*(2+envelope)
    flight.require(abs(sum(original)+sum(product)-1) <= error, "Incomplete final position record")
    mid = {",".join(map(str,k)):Q(v,4*d1*d1) for k,v in sorted(coins.items())}
    flight.require(abs(sum(mid.values())-sum(product)) <= error+eps*(2+eps), "Conversion record was lost")
    flight.require(exchange[0] == -sum(mid.values()), "Missing weak-singlet coherence")
    return dict(original_stock=original+[sum(product)], converted_single=product,
                electric_charge=[x+y for x,y in zip(original, product, strict=True)],
                product_exchange_at_service_and_landing=exchange), mid, error


def experiment():
    chart = flight.wiring()
    reference = read_json(flight.RECEIPT)
    flight.require(chart == reference["chart"], "Post-contact preparations differ")
    measured = Q(reference["predicted_gain"])
    lo, hi = map(Q, reference["gain_bounds"])
    uncertainty = max(abs(measured-lo),abs(measured-hi))
    records = []
    for gain in (Q(flight.KAPPA), Q(0)):
        for vacancy in (-1, 0):
            for tag in flight.TAGS:
                for launch in (4,5):
                    panels, mid, err = propagate(tag, launch, vacancy, gain, True)
                    parked, _, parked_error, _ = flight.taylor(tag,vacancy,launch,gain,2*HALF,native=True)
                    predicted_gain = measured if gain == flight.KAPPA else gain
                    predicted, _, propagation_error = propagate(tag, launch, vacancy, predicted_gain, False)
                    # The centred interaction varies by 2 dK on adjacent double/vacancy pairs.
                    width = propagation_error
                    if gain == flight.KAPPA and tag == 6 and vacancy == 0:
                        width += 4*(2*HALF)*uncertainty
                    flight.require(all(abs(x-y) <= err+width for name in panels for x,y in
                                       zip(panels[name],predicted[name], strict=True)), "Held forecast missed")
                    if vacancy < 0 or tag == 5:
                        flight.require(not mid and all(abs(x-y) <= err+parked_error for x,y in
                                       zip(panels["original_stock"][:6],parked, strict=True)),
                                       "The quiet service altered a record")
                    records.append(dict(gain=str(gain), vacancy_at_mouth=vacancy==0, tag=tag, launch=launch,
                                        parked=[flight.bins(p,parked_error) for p in parked],
                                        live={name:[flight.bins(p,err) for p in values]
                                              for name,values in panels.items()},
                                        collar_coin_contrast_flux={k:flight.bins(v, err) for k,v in mid.items()},
                                        forecast_reading_error_upper=flight.bins(width,0)[1]))
    return dict(chart=chart, half_exposure=str(HALF), analysis_exposure=str(2*HALF),
                fresh_service=[chart["ring"][EDGE],chart["ring"][RIGHT]], units_per_bin=f"1/{flight.SCALE}",
                gain_calibration=dict(estimate=str(measured), bounds=[str(lo),str(hi)]), records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    result = experiment()
    if args.write:
        RECEIPT.write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8", newline="\n")
    else:
        flight.require(matches(RECEIPT,result),"Mid-flight service receipt differs")
    print("Verified the live primary repair, surviving stocks and conserved-charge arrivals.")
