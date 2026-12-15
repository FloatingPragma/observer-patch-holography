"""One joint clock for two negative arrivals, with the donor fields retained."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import single_end as end

m = end.gap.m
DONORS = (7, 11)
BLANK = (5,)*6+(0, 5, 0, 0, 0, 5, 0, 0, 0, 0)
SIGNS = tuple(product((1, -1), repeat=2))
PHASES = ((1, 1), (-1j, -1j), (-1j, 1), (1, -1j))
REPEATS = 16
EXTRA = .00001


def field_work(links, f, routed):
    initial = m.preparation(f, -3-f)[1][0]
    labels = m.BLANK if routed else BLANK
    exterior = m.exterior(links, initial, labels=labels)
    strict = m.supply(links, exterior)
    field = list(initial)
    if routed:
        # Send the lower at index 6 to 11, restoring all intermediate labels.
        labels = list(labels)
        for i in (*range(6, 11), *range(9, 5, -1)):
            t = m.swap_term(labels[i], labels[i+1], field[i])
            labels[i], labels[i+1], field[i] = t.left, t.right, t.flux
        assert tuple(labels) == BLANK
    return field, strict


def machinery(field, right, extra=0.):
    """Enumerate both transfers and all binding fields in one nine-word sector."""
    cells = (8, right)
    positions = list(product(*[(d, c, c+1) for d, c in zip(DONORS, cells, strict=True)]))
    fields, words = [], []
    for sites in positions:
        x, e = list(BLANK), list(field)
        for d, site in zip(DONORS, sites, strict=True):
            for i in range(d, site):
                t = m.swap_term(x[i], x[i+1], e[i])
                x[i], x[i+1], e[i] = t.left, t.right, t.flux
        fields.append(e)
        words.append(x)
    cost = np.sum(np.square(fields), axis=1)/m.PHASE_DENOMINATOR
    idle = np.diag(cost-cost[0])
    h = idle.copy()
    mixed = np.zeros(len(words), dtype=int)
    for c in cells:
        for i, (x, e) in enumerate(zip(words, fields, strict=True)):
            t = m.swap_term(x[c], x[c+1], e[c])
            j = words.index(x[:c]+[t.left, t.right]+x[c+2:])
            assert fields[j] == e[:c]+[t.flux]+e[c+1:]
            mixed[i] += i != j
            h[i, i] += m.RATE
            h[i, j] -= m.RATE
    # Nonlocal sensitivity control. It vanishes on each isolated charge.
    h += np.diag(extra*mixed*(mixed-1)/2)
    return expm(-1j*h), expm(-1j*idle)


def signed(unit, starts):
    """Retain the four first-answer columns and both signs at each end."""
    # The indices give the returned words for the selected four paths.
    i, j = starts
    idx = [0, 1+j, 3*(1+i), 3*(1+i)+1+j]
    transform = np.array([[1, b, a, a*b] for a, b in SIGNS], float)
    v = np.zeros((9, 4), complex)
    v[idx] = transform.T/4
    first = transform[:, 3]
    hold = np.linalg.matrix_power(unit, end.LAG)
    results = []
    for initial in (v, hold @ v):
        row = []
        w = initial
        for _ in range(3*REPEATS+2):
            # Undo the routing. A missed cell gives zero to the joint score.
            values = []
            for x, y in PHASES:
                ports = transform @ (np.array([1, y, x, x*y])[:, None]*w[idx])/2
                values.append(first @ (abs(ports)**2) @ first)
            a, b, c, d = values
            row.append((a-b)+1j*(c+d))
            w = unit @ w
        results.append(row)
    early, late = results
    return np.array([early[:-1], early[1:], late[:-1]])


def match(unit, idle, starts):
    z = signed(unit, starts)*signed(idle, starts).conj()
    for _ in range(REPEATS):
        z = (z[:, :-3]+z[:, 1:-2]+z[:, 2:-1]+z[:, 3:])/4
    return (.5+np.column_stack((z.real, z.imag))/16).round(11).tolist()


def compare(field, right, anchor, extra=0.):
    live, wait = machinery(field, right, extra)
    banks = [match(live, wait, q) for q in product((0, 1), repeat=2)]
    lines = [end.line(bank, joint=True) for bank in banks]
    value = sum(lines)/4
    return dict(sites=[8, right], banks=banks, paired=end.bounds(value),
                difference=end.bounds(value-2*anchor), anchored_keV=end.bounds(511*value/anchor))


def read(mounted=False):
    links = m.waves.wiring(mounted)
    data = Path(end.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    calibration = json.loads(data)
    assert calibration["manifest_sha256"] == m.step.PIN
    trials = []
    for f in (-1, -2):
        row, = [r for r in calibration["panels"] if r["field"] == f]
        a, b = map(end.line, row["ends"]["receiver"]["matched"])
        anchor = (a+b)/2
        if f == -1:
            control_anchor = anchor
        for routed in (False, True):
            field, strict = field_work(links, f, routed)
            trials.append(dict(field=f, routed=routed, strict=strict, writes=field,
                               trials=[compare(field, j, anchor) for j in (12, 14)]))
    changed = compare(trials[0]["writes"], 12, control_anchor, EXTRA)
    return dict(release=m.step.s.RELEASE, manifest_sha256=m.step.PIN, archive_sha256=m.step.DIGEST,
                level=4, seed=m.step.s.SEED, path=list(m.PATH), labels=list(BLANK),
                single_sha256=sha256(data).hexdigest(), delay_sums=REPEATS, lag=end.LAG,
                calibration_keV=511, settings=trials, extra=EXTRA, changed=changed,
                electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
