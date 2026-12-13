"""An exchange calorimeter read only in reciprocal electric changes at two mouths."""

from functools import cache
import json
from math import pi, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, repair_terms, swap_term,
)
from ..coherent_reference import measure
from . import weak_coincidence as q, weak_kick as k, weak_crossing as crossing

V, U, L, D = LABELS = (0, 4, 5, 6)
SEED = 79044661258026
# mode, i instrument, j instrument, scored flags, weight in odd probability
MENU = (
    ("charge", "swap", "swap", (0, 1), 1),
    ("load", "find_V", "swap", (1, 0), 2),
    ("load", "find_V", "find_V", (1, 1), -4),
    ("load", "swap", "find_D", (1, 1), 2),
    ("load", "find_D", "find_D", (1, 1), -4),
)
SWAP = np.eye(16).reshape(4, 4, 16).swapaxes(0, 1).reshape(16, 16)


def setup():
    """Reserve V and D behind each probe, with balanced backing at both stops."""
    q.z.p.check_opening()
    a, b, c = crossing.o.A, crossing.o.B, crossing.o.C
    z = q.z.CONTACTS[0][1]
    if (b, 3, c, 0) not in q.z.p.passage.GATES and (c, 0, b, 3) not in q.z.p.passage.GATES:
        raise ValueError("Check backing contact")
    if (a, 8, b, 10) not in q.z.p.passage.GATES or (a, 2, z, 1) not in q.z.p.passage.GATES:
        raise ValueError("Check electric probes")
    # Three extra colours at Z, three at C. C sends three thirds to B.
    if sum(CHARGE_THIRDS[x] for x in (1, 2, 3)) != 3:
        raise ValueError("Colour backing")
    for start, end, extra in ((V, U, 0), (D, L, 3)):
        for mouth in (start, end):
            stock = [mouth, D, V]+[1, 2, 3]*3
            if sum(CHARGE_THIRDS[x] for x in stock) != 6-extra:
                raise ValueError("Unbalanced probe")


def pulse(mode, sign=1):
    """The first slot makes a closed trip to Z or receives three antipodal pairs."""
    if mode == "load":
        return measure.phases(-sign)[list(LABELS)]**3
    if mode != "charge":
        raise ValueError("Unknown pulse")
    out = []
    for x in LABELS:
        step = swap_term(x, V, -6)
        back = swap_term(step.left, step.right, step.flux)
        if (back.left, back.right, back.flux) != (x, V, -6):
            raise ValueError("Open return")
        change = (step.flux**2-36)/36
        dwell = (2 if sign == 1 else 6)*pi/3
        out.append(np.exp(-1j*change*dwell))
    return np.array(out)


def change(name):
    """Probability of any nonzero electric change. Its sign is fixed per probe."""
    result = []
    for x in LABELS:
        if name == "swap":
            events = (swap_term(x, V, -6),)
        elif name in ("find_D", "find_V"):
            events = repair_terms(x, V if name == "find_D" else D, -6)
        else:
            raise ValueError("Unrecognized terminal probe")
        result.append(sum(float(t.amplitude)**2 for t in events if t.flux != -6))
    return np.array(result)


@cache
def instruments(gain=1., sign=1):
    """Four complete effects per setting in 00,01,10,11 order."""
    angle = pi*gain/4
    mixer = np.cos(angle)*np.eye(16)+1j*np.sin(angle)*SWAP
    plates = {key: pulse(key, sign) for key in ("load", "charge")}
    effects = []
    for mode, left, right, _, _ in MENU:
        u = mixer*np.repeat(plates[mode], 4)
        l, r = change(left), change(right)
        flags = np.kron(np.array([1-l, l]), np.array([1-r, r]))
        effects.append(u.conj().T@(flags[:, :, None]*u))
    return np.array(effects)


def marginal(words, v, copied=False):
    """Average two-slot input, tracing every unused position before the probes."""
    weights = 4**np.arange(12, dtype=np.int64)
    keys = words@weights
    order = keys.argsort()
    rho = np.zeros((16, 16), complex)
    edges = k.w.ob.marker.frame_turns.CELL_SEAMS
    for i, j in edges:
        target = keys+(words[:, j]-words[:, i])*(weights[i]-weights[j])
        swap = order[np.searchsorted(keys[order], target)]
        if not np.array_equal(keys[swap], target):
            raise ValueError("Incomplete word list")
        # For a fixed inventory the only compatible words differ by the swap.
        pattern = 4*words[:, i]+words[:, j]
        rho[np.diag_indices(16)] += np.bincount(pattern, abs(v)**2, minlength=16)
        mask = words[:, i] != words[:, j]
        if copied:
            mask &= (words[:, i] >= 2) == (words[:, j] >= 2)
        ab = pattern[mask]
        np.add.at(rho, (ab, pattern[swap[mask]]), v[mask]*v[swap[mask]].conj())
    return rho/len(edges)


def preparations():
    for name, words, v, rate, copied in k.preparations():
        if name != "bare":
            yield name, rate, marginal(words, v, copied)
    words, columns = crossing.columns()
    # The orthogonal copy is independently supplied to test the detector.
    yield "second", 1., marginal(words, columns[:, 3])
    rate, pair = q.bank("direct", None)
    v = np.repeat(k.w.chamber()[2]@pair, 126)/sqrt(66*126)
    yield "coherent", rate, marginal(words, v)


def read(banks):
    if len(banks) != len(MENU):
        raise ValueError("Missing voltage setting")
    costs = np.zeros(2)
    for bank, (_, _, _, (a, b), value) in zip(banks, MENU, strict=True):
        lo, hi = q.interval(bank, (1+2*a+b,))
        costs += sorted([30*value*lo, 30*value*hi])
    return costs.tolist()


def sample(rng, rho, rate, gain=1., sign=1):
    probs = np.einsum("abij,ji->ab", instruments(gain, sign), rho).real
    if np.min(probs) < -1e-12 or np.max(abs(probs.sum(axis=1)-1)) > 1e-12:
        raise ArithmeticError("Incomplete terminal distribution")
    counts = [q.sample(rng, rate, np.clip(p, 0, 1)) for p in probs]
    return dict(counts=counts, price=read(counts))


def run():
    setup()
    rng = np.random.default_rng(SEED)
    panels = {}
    controls = {}
    for key, rate, rho in preparations():
        panels[key] = sample(rng, rho, rate)
        if key == "prepared":
            controls["reversed"] = sample(rng, rho, rate, sign=-1)
            controls["half"] = sample(rng, rho, rate, gain=.5)
            controls["off"] = sample(rng, rho, rate, gain=0.)
    diffs = {k: q.p.difference(panels["prepared"]["price"], panels[k]["price"])
             for k in ("zero", "last")}
    return dict(seed=SEED, trials=q.TRIALS, panels=panels, controls=controls, excess=diffs)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
