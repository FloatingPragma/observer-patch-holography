"""Two-lower return at the same three gateways as the single-charge source."""

from math import cos, hypot, pi, sin

import numpy as np
from scipy.linalg import expm

from ....dynamics import PHASE_DENOMINATOR, RATE, Sector
from ....research.free_records.box import cli
from . import formation as m

C, A, B, D = m.PATH[7], m.PATH[8], m.DONOR, m.PATH[6]
E = m.PATH[9]
LEAVES = (A, B, D)
ORDER = (A, B, D, A, B, D, B, A)
PULSES = {1: C, 4: A, 5: C}
PHASES = np.exp(2j*pi*np.arange(7)/7)


def prepare(links, f, b):
    """Park the neutral at 1938. Preserve all charge writes through the transposition."""
    assert [links[C, j] for j in LEAVES] == [7, 21, 28]
    base = m.preparation(f, b)[1][0]
    source = m.supply(links, m.exterior(links, base))
    labels = {C: 5, D: 5, B: 4, A: 0, m.PATH[9]: 0}
    flux = {(C, B): source["final"], (C, A): b, (C, D): -f, (A, m.PATH[9]): base[8]}
    before = flux.copy()
    for i, j in ((C, B), (C, A), (A, m.PATH[9]), (C, A), (C, B)):
        assert (i, j) in links
        t = m.swap_term(labels[i], labels[j], flux[i, j])
        labels[i], labels[j], flux[i, j] = t.left, t.right, t.flux
    parked = labels.pop(m.PATH[9])
    assert parked == 4 and labels == {C: 5, D: 5, B: 0, A: 0}
    assert flux == before
    return Sector([(C, j) for j in LEAVES], labels, [flux[C, j] for j in LEAVES])


def turns(s, odd=False, equal=1, rate=RATE):
    """Odd control in wedge order C,A,B,D. The equal factor acts on both 00 and 11."""
    result = {}
    for k, j in enumerate(LEAVES):
        h = s._generator([k])
        if rate != RATE:
            price = np.diag(s.electric)
            h = price+(rate/RATE)*(h-price)
        fixed = s.swaps[k] == np.arange(len(s.words))
        if odd:
            for i, word in enumerate(s.words):
                between = sum(word[s.owners.index(a)] == 5 for a in LEAVES[:k])
                if not fixed[i] and between % 2:
                    h[i, s.swaps[k, i]] *= -1
        u = expm(-1j*h)
        u[fixed] *= equal
        result[j] = u
    return result


def rates(s, gates, order=ORDER, mark=False, source=None):
    """Evaluate seven pulses at once. Keep marked alternatives in separate columns."""
    v = np.tile((s.launch() if source is None else source)[:, None], (1, len(PHASES)))
    for n, j in enumerate(order, 1):
        v = gates[j] @ v
        if n in PULSES:
            occupied = np.array([w[s.owners.index(PULSES[n])] == 5 for w in s.words])
            v[occupied] *= np.tile(PHASES, v.shape[1]//len(PHASES))
            if n == 1 and mark:
                v = np.hstack((v*occupied[:, None], v*~occupied[:, None]))
    returned = [w[s.owners.index(C)] == w[s.owners.index(D)] == 5 for w in s.words]
    return (abs(v[returned])**2).reshape(-1, len(PHASES)).sum(axis=0).tolist()


def with_upper(s, outer_flux):
    """Keep the original neutral upper at B and include the parked seat E in the support."""
    initial = dict(zip(s.owners, s.initial, strict=True))
    initial[B] = 4
    initial[E] = 0
    return Sector([*s.edges, (A, E)], initial, [*s.fluxes[0], outer_flux])


def neutral_source(s, pulse):
    """CA, isolated CB on vacancy and upper, CA. Then phase the upper at A."""
    move = s.swaps[0]
    v = (expm(-1j*s._generator([1])) @ s.launch()[move])[move]
    v[np.array([w[s.owners.index(A)] == 4 for w in s.words])] *= pulse
    return v


def compare_neutrals(s):
    gates = turns(s)
    minus = neutral_source(s, 1j)
    # Edge 3 exchanges A and E. Use the already booked CA and CB
    # exchanges to transpose B and E with A and C restored.
    def route(indices):
        v = minus
        for k in indices:
            v = v[s.swaps[k]]
        return rates(s, gates, source=v)

    return dict(ab=route([]), ae=route([1, 0, 3, 0, 1]), be=route([3]),
                even=rates(s, gates, source=neutral_source(s, -1j)),
                quarter=rates(s, gates, source=neutral_source(s, 1)))


def harmonic(bank):
    return np.mean(np.asarray(bank)*PHASES**-3)


def prediction(start):
    """Independent product of calibrated local contacts, including spectator waits."""
    a, b, d = start
    shifts = [((t+3)**2-t*t)/PHASE_DENOMINATOR for t in (a, b, d-3)]

    def contact(delta):
        w = hypot(RATE, delta/2)
        return (RATE*sin(w)/w)**2, cos(w)+1j*(delta/2)*sin(w)/w

    (pa, _), (pb, _), (pd, stay_conj) = map(contact, shifts)
    return (-pa**2*(1-pa)*pb**2*pd*stay_conj**2
            * np.exp(-1j*(shifts[0]+shifts[1]-2*shifts[2])))


def read(mounted=False):
    links = m.waves.wiring(mounted)
    rows = []
    for f, b in m.SETTINGS:
        s = prepare(links, f, b)
        native = turns(s)
        bank = rates(s, native)
        calibrated = prediction(s.fluxes[0])
        ratio = harmonic(bank)/calibrated
        joint = with_upper(s, m.preparation(f, b)[1][0][8])
        rows.append(dict(field=f, bridge=b, outward=list(s.fluxes[0]), registered=bank,
                         odd=rates(s, turns(s, odd=True)),
                         disguised=rates(s, turns(s, odd=True, equal=1j)),
                         marked=rates(s, native, mark=True),
                         half_exchange=rates(s, turns(s, rate=RATE/2)),
                         neutral=compare_neutrals(joint),
                         neutral_half=rates(joint, turns(joint, rate=RATE/2),
                                            source=neutral_source(joint, 1j)),
                         expected=[float(calibrated.real), float(calibrated.imag)],
                         ratio=[float(ratio.real), float(ratio.imag)]))
    return dict(release=m.step.s.RELEASE, manifest_sha256=m.step.PIN,
                archive_sha256=m.step.DIGEST, level=4, seed=m.step.s.SEED, centre=C,
                contacts=list(ORDER), after_counts=[[n, j] for n, j in PULSES.items()],
                terminal_lower=[C, D], neutral_seats=[A, B, E],
                panels=rows, electron_identified=False)


if __name__ == "__main__":
    cli(read, __file__)
