"""Angular memory and a conditional dilation test using two electric meters."""
from hashlib import sha256
import json

import numpy as np
from scipy.special import sph_harm_y
from scipy.stats import chi2, norm

from ..chime import memory
from . import balance, journal_range, reader, surface
from .gap_clock import HASH
from .law import HERE, BOOKINGS

DEGREES = range(1, 7)
CUT = norm.isf(.05 / (2 * 4 * len(DEGREES)))


def bearings(info):
    vertices = surface.chart(info['faces']).xyz
    centres = vertices[np.asarray(info['faces'])].sum(axis=1)
    return centres / np.linalg.norm(centres, axis=1, keepdims=True)


def basis(x, ell):
    polar, az = np.arccos(x[:, 2]), np.arctan2(x[:, 1], x[:, 0])
    y = sph_harm_y(ell, np.arange(ell+1)[:, None], polar, az)
    return np.sqrt(4*np.pi) * np.vstack([y[0].real, np.sqrt(2)*y[1:].real,
                                         np.sqrt(2)*y[1:].imag]).T


def instrument(info):
    x = bearings(info)
    D = balance.design(info)[0]
    return [D.T @ basis(x, ell) for ell in DEGREES]


def meter(info, raw):
    """Extract just the paired means and closing words at both ends."""
    pair = reader.layout(info).pair
    slots = memory.chart(info)[2]
    copies = []
    def block(offset):
        start = 3 + 8*offset
        return np.ascontiguousarray(raw[:, :, start:start+24]).view('<f8')
    opening, closing = (block(0)+block(3))/2, block(18)
    for h in pair.T:
        pos = np.argmax(slots[h] == np.arange(len(h))[:, None], axis=1)
        np.testing.assert_array_equal(slots[h, pos], np.arange(len(h)))
        copies.append(np.array([opening[:, h, pos], closing[:, h, pos]]))
    np.testing.assert_array_equal(*copies)
    return copies[0]


def orthogonal(w):
    q, r = np.linalg.qr(w)
    if np.linalg.cond(r) > 1.e5:
        raise ValueError('dependent angular reports')
    return q


def positive_scale(a, b, cut=CUT):
    """Hull of positive k with |b-ka| <= cut*hypot(1,k). None = no upper bound."""
    # Scan angles atan(k). All interior boundary points are known analytically.
    r = np.hypot(a, b)
    if r <= cut:
        return [0., None]
    phi = np.arctan2(b, a)
    eps = np.arcsin(cut/r)
    intervals = [(max(0., phi+j*np.pi-eps), min(np.pi/2, phi+j*np.pi+eps))
                 for j in [-1, 0, 1]]
    good = [(l, u) for l, u in intervals if l <= u and l < np.pi/2 and u > 0]
    if not good:
        return []
    return [float(np.tan(good[0][0])),
            None if good[-1][1] == np.pi/2 else float(np.tan(good[-1][1]))]


def eliminate(bands):
    """Eliminate one unknown positive gain, including all pairwise inequalities."""
    if not all(b['scale'] for b in bands):
        return []
    low, high = 0., np.inf
    for b in bands:
        for c in bands:
            i, j = b['degree'], c['degree']
            l, u = b['scale'][0], c['scale'][1]
            if l > 0 and u is not None and i != j:
                bound = (l/u)**(1/(i-j))
                if i > j:
                    low = max(low, bound)
                else:
                    high = min(high, bound)
    if low > high:
        return []
    return [low, None if np.isinf(high) else high]


def energy(y):
    ss = float(np.sum(y*y))
    return dict(df=y.size, square=ss, upper=float(chi2.sf(ss, y.size)))


def read(w, meters, n):
    o, c = meters
    if len(o) <= 2*n:
        raise ValueError('short history')
    # A matched opening always uses the NEXT label. No last unpaired closing.
    averages = [c[:n], o[1:n+1], o[n+1:2*n+1]]
    train, early, late = y = np.array([x.mean(axis=0) for x in averages])*np.sqrt(n/3)
    whole = orthogonal(np.column_stack(w))
    bands = []
    for ell, v in zip(DEGREES, w):
        q = orthogonal(v)
        template = train @ q
        weight = q @ (template / np.linalg.norm(template))
        a, b = float(early @ weight), float(late @ weight)
        bands.append(dict(degree=ell, early=a, late=b, scale=positive_scale(a, b),
                          steady=energy((late-early) @ q / np.sqrt(2))))
    diagnostics = dict(
        bands=bands, relative_radius=eliminate(bands),
        steady=energy((late-early) @ whole / np.sqrt(2)),
        blank=energy(o[0] @ whole / np.sqrt(3)),
        differences=energy((o[1:2*n+1]-c[:2*n]) @ whole / np.sqrt(6)),
        # Original unwhitened moment maps in meter units, no gain correction.
        moments=(y @ np.column_stack(w)*np.sqrt(3/n)).tolist())
    return y @ whole, diagnostics


def compare(rows):
    train, early, late = np.asarray(rows).transpose(1, 0, 2)
    u = train/np.linalg.norm(train, axis=1, keepdims=True)
    score = late @ u.T
    return dict(early=(early @ u.T).tolist(), late=score.tolist(),
                winners=score.argmax(axis=1).tolist(),
                no_overlap_upper=norm.sf(score.diagonal()).tolist(),
                steady=energy((late-early)/np.sqrt(2)))


def delivery(key):
    manifest = (HERE/'manifest.json').read_bytes()
    if sha256(manifest).hexdigest() != HASH:
        raise ValueError('changed archive')
    info, tape, signs, rc = journal_range.receive(HERE/'records'/key)
    if rc != json.loads(manifest)[key]['receipts'] or rc[0]['active_sha256'] != rc[1]['active_sha256']:
        raise ValueError('different deliveries')
    _, raw, _ = journal_range.active_chain(info, tape, signs, rc[0]['active_sha256'])
    return {k: info[k] for k in ('level', 'partners', 'faces')}, raw


def analyze(level, n):
    rows, records = [], {}
    ref = None
    for l, seed in BOOKINGS:
        if l != level:
            continue
        key = f'L{l}-{seed}'
        info, raw = delivery(key)
        w = instrument(info)
        if ref is None:
            ref = w
        # Both home and seam order must be common for cross-identification.
        np.testing.assert_array_equal(np.column_stack(ref), np.column_stack(w))
        row, records[key] = read(w, meter(info, raw), n)
        rows.append(row)
    return dict(n=n, records=records, comparison=compare(rows))


def collect():
    return dict(manifest=sha256((HERE/'manifest.json').read_bytes()).hexdigest(),
                cut=float(CUT), primary=analyze(2, 21), short=analyze(1, 2))


if __name__ == '__main__':
    print(json.dumps(collect(), indent=2, allow_nan=False))
