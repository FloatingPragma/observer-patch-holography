"""Two-lower return at the same three gateways as the single-charge source."""

from math import cos, hypot, pi, sin

import numpy as np
from scipy.linalg import expm

from ....dynamics import PHASE_DENOMINATOR, RATE, Sector
from ....research.free_records.box import cli
from . import formation as m

C, A, B, D = m.PATH[7], m.PATH[8], m.DONOR, m.PATH[6]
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


def rates(s, gates, order=ORDER, mark=False):
    """Evaluate seven pulses at once. Keep marked alternatives in separate columns."""
    v = np.tile(s.launch()[:, None], (1, len(PHASES)))
    for n, j in enumerate(order, 1):
        v = gates[j] @ v
        if n in PULSES:
            occupied = np.array([w[s.owners.index(PULSES[n])] == 5 for w in s.words])
            v[occupied] *= np.tile(PHASES, v.shape[1]//len(PHASES))
            if n == 1 and mark:
                v = np.hstack((v*occupied[:, None], v*~occupied[:, None]))
    return (abs(v[0])**2).reshape(-1, len(PHASES)).sum(axis=0).tolist()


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
        rows.append(dict(field=f, bridge=b, outward=list(s.fluxes[0]), registered=bank,
                         odd=rates(s, turns(s, odd=True)),
                         disguised=rates(s, turns(s, odd=True, equal=1j)),
                         marked=rates(s, native, mark=True),
                         half_exchange=rates(s, turns(s, rate=RATE/2)),
                         expected=[float(calibrated.real), float(calibrated.imag)],
                         ratio=[float(ratio.real), float(ratio.imag)]))
    return dict(release=m.step.s.RELEASE, manifest_sha256=m.step.PIN,
                archive_sha256=m.step.DIGEST, level=4, seed=m.step.s.SEED, centre=C,
                contacts=list(ORDER), after_counts=[[n, j] for n, j in PULSES.items()],
                terminal_lower=[C, D], panels=rows, electron_identified=False)


if __name__ == "__main__":
    cli(read, __file__)
