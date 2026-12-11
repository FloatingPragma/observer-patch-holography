"""Read the inertia dial on every product of the specified strict birth.

The recorded pointer compares a signed current with the independently driven
two-site reference. Its decoder sees signs, counts and dial positions only.
"""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import cos, log, sin, sqrt
from pathlib import Path

import numpy as np

from .dial import MAX_BALANCE_STEPS, MIN_NUMERIC_ALLOWANCE, measured, public_readout, reduce_dial


HERE = Path(__file__).resolve().parent
SCALE = 10**12
SHOTS = 2**25
H = Fraction(1, 3)

# The sudden-preparation sampler moves one event at each of two settings on
# macOS arm64. These digests bind every raw count, setting and decoded interval.
POINTER_RECEIPTS = {
    "8a8c302572654c83464706b72a349213e0b823f67807a889ab85c4c823ffa083",  # deposited
    "44f8f12e58a136e66d102290da08ce0e016382612f3bb7654e7c8b4808475d7e",  # macOS arm64
}


def winding_field(n):
    """Electric work above home from a signed winding word at printed c4."""
    w, r = np.divmod(n, 10)
    return (10*w*w + 2*w*r + r)/4


def exchange(state, n_min, parity, angle):
    """One disjoint matching of odd-exchange projectors, up to a common phase."""
    first = (parity-n_min) % 2
    count = (len(state)-first)//2
    a = state[first:first+2*count:2]
    b = state[first+1:first+2*count:2]
    c, s = cos(angle/2), 1j*sin(angle/2)
    a[:], b[:] = c*a+s*b, s*a+c*b


def ramp(steps, waits=0):
    """Prepare a repeatable packet with finite depth and no spectral filter."""
    radius = 3*(steps+waits)+3
    n = np.arange(-radius, radius+1)
    state = np.zeros(len(n), complex)
    state[radius] = 1
    field = np.exp(-1j*float(H)*winding_field(n))
    for j in range(steps+waits):
        x = min(1., (j+.5)/steps)
        angle = float(H)*x*x*(3-2*x)
        exchange(state, -radius, 0, angle/2)
        exchange(state, -radius, 1, angle)
        exchange(state, -radius, 0, angle/2)
        state *= field
    if abs(np.linalg.norm(state)-1) > 1e-11 or np.any(state[:2]) or np.any(state[-2:]):
        raise ValueError("The preparation exceeded its exact finite causal support")
    return n, state


def response(n, state, turns, *, marked=False):
    """Current on mirror-balanced preparations after one full c4 field dwell."""
    values = []
    for sign in (-1, 1):
        field = winding_field(n) + sign*turns*n/6
        means = []
        for before in (state, state[::-1]):
            after = before*np.exp(-1j*float(H)*field)
            # Choosing either matching with probability 1/2 gives slope Im<C1>.
            # A retained which-holder record erases every adjacent cross term.
            current = 0. if marked else float(np.vdot(after[:-1], after[1:]).imag)
            means.append(current)
        values.append(sum(means)/2)
    return (values[0]-values[1])/2


def echo_hand(turns):
    """Signed two-site quadrature, retaining the zero-bias compensation booking."""
    signed = []
    initial = np.array([1., 0.], dtype=complex)
    exchange(initial, 0, 0, np.pi/2)
    initial[1] *= -1j  # Local quarter-turn on the second stock output gives real amplitudes.
    for s in (-1, 1):
        # On the two sharp dressed endpoints before and after the full swap,
        # the phases come from F^2/36. The common external electric work cancels.
        f = s*turns
        first = np.exp(-1j*float(H)*np.array([f*f, (f+3)**2])/36)
        second = np.exp(-1j*float(H)*np.array([0, 9])/36)
        pair = first*initial
        pair = (second*pair[::-1])[::-1]
        signed.append(float(2*(pair[0].conjugate()*pair[1]).imag))
    return (signed[0]-signed[1])/2


def counts(rng, up, down):
    """Counts retain the four source branches and the quiet pointer outcome."""
    p = int(round(up*SCALE))
    m = int(round(down*SCALE))
    if min(p, m, SCALE-p-m) < 0:
        raise ValueError("Invalid pointer laws")
    law = np.tile([p,m,SCALE-p-m],4)/(4*SCALE)
    return rng.multinomial(SHOTS,law).reshape(4,3).tolist()


def balance_counts(rng, stock, hand, dial):
    # The observer's independent equipment coin selects stock or hand.
    # A signed dial chooses the hand polarity and its probability of firing.
    active = (1+abs(dial))/2
    mean = (stock-dial*hand)/2
    return counts(rng,(active+mean)/2,(active-mean)/2)


def run_panel(n, state, turns, seed, error, marked=False):
    rng = np.random.default_rng(seed)
    hand = echo_hand(turns)
    target = response(n,state,turns,marked=marked)
    ref = counts(rng,(1+hand)/2,(1-hand)/2)
    readings = []
    # Sign bisection. The first pointer compatible with zero is the null.
    low, high = -1., 1.
    for _ in range(MAX_BALANCE_STEPS):
        dial = (low+high)/2
        counter = balance_counts(rng,target,hand,dial)
        readings.append(dict(dial=dial,counts=counter))
        bl,bh = measured(counter,error,SHOTS)
        if bl > 0:
            low = dial
        elif bh < 0:
            high = dial
        else:
            break
    return dict(turns=turns,seed=seed,reference=ref,readings=readings,
                dial=reduce_dial(ref,readings,error,SHOTS))


def build():
    source = json.loads((HERE/"coil.json").read_bytes())
    # Freeze all source/detector choices before drawing fresh pointer records.
    recipes = [("standard",192,0,6,False),("held_smaller_force",192,0,3,False),
               ("held_ramp_length",384,0,6,False),("held_wait",192,12,6,False),
               ("sudden",1,0,6,False),("which_holder",192,0,6,True)]
    maximum = (MAX_BALANCE_STEPS+1)*len(recipes)
    error = sqrt(2*log(2*maximum/.01)/SHOTS)+MIN_NUMERIC_ALLOWANCE
    panels = {}
    for i,(label,steps,waits,turns,mark) in enumerate(recipes):
        n, state = ramp(steps,waits)
        panel = run_panel(n,state,turns,6120340+i,error,mark)
        panels[label] = dict(ramp_bookings=steps,extra_waits=waits,which_holder=mark,**panel)
    out = dict(source=source,shots=SHOTS,max_settings=maximum,numeric_allowance=MIN_NUMERIC_ALLOWANCE,
               field_exposure=str(H),load_contrast=8,outcomes=["up","down","quiet"],
               comparisons="Seeded pointer draws from calculated packet and hand probabilities, pooled over all four native opening branches",
               panels=panels)
    if public_readout(out) != {k:p["dial"] for k,p in panels.items()}:
        raise ValueError("The patch readout and recorded dial disagree")
    return out


def matches_receipt(replayed, recorded):
    digests = {
        sha256(json.dumps(tape, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()).hexdigest()
        for tape in (replayed, recorded)
    }
    return len(digests) == 1 or digests == POINTER_RECEIPTS


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("write","verify","read"):
        mode.add_argument("--"+name,action="store_true")
    args = parser.parse_args()
    path = HERE/"observer_scale.json"
    if args.read:
        # This entry point needs only the public counters, no Hamiltonian or ground line.
        print(json.dumps(public_readout(json.loads(path.read_bytes())),indent=2))
    else:
        result = build()
        if args.write:
            path.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8",newline="\n")
        elif not matches_receipt(result, json.loads(path.read_bytes())):
            raise SystemExit("Weighing dial, heralds or pulse records differ")
        else:
            print("Verified the all-birth preparation, force balance, controls and held readings.")
