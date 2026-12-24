"""Does the signed Weave drive transport a charge determined by local load?"""
from hashlib import sha256
import json

import numpy as np

from ..chime import sphere
from ..unison_dwell import read
from . import field
from .law import BOOKINGS, HERE


def endpoints(info):
    """Map local partner order to common corner-pair order by incidence alone."""
    faces = [set(f) for f in info['faces']]
    sides = [[tuple(sorted(faces[i] & faces[j])) for j in row]
             for i, row in enumerate(info['partners'])]
    labels = sorted({s for row in sides for s in row})
    if any(len(s) != 2 for s in labels):
        raise ValueError('invalid shared side')
    slots = {s: k for k, s in enumerate(labels)}
    index = np.array([[slots[s] for s in row] for row in sides])
    direction = np.where(np.arange(len(sides))[:, None] < info['partners'], 1, -1)
    return index, direction


def local(info, tape, signs):
    """Each home sees its own three gains. Compare with the drive decoder."""
    n, t = len(info['faces']), info['passes']
    codes = sphere._codes(info).reshape(n,t,3).transpose(1,0,2).astype(int)
    old, new = codes//27, codes//3 % 3
    gain = new-old
    marks = np.where(gain > 0, signs[:,:,None], signs[:,np.asarray(info['partners'])])
    marked = marks*gain
    index, direction = endpoints(info)
    ordinary, signed = field.reports(info, tape, signs)
    if not (np.array_equal(ordinary[:,index]*direction, gain) and
            np.array_equal(signed[:,index]*direction, marked)):
        raise ValueError('contact decoder and drive decoder disagree')
    if np.any(marked.sum(axis=(1,2))) or np.any(gain.sum(axis=(1,2))):
        raise ValueError('unbalanced endpoint copies')
    return old[:,:,0], new[:,:,-1], gain, marked


def counts(delta, gain, marked):
    ordinary = gain.sum(axis=-1)
    signed = marked.sum(axis=-1)
    failure = signed != delta
    return dict(writes=len(delta), home_writes=delta.size,
                ordinary_failures=int(np.count_nonzero(ordinary != delta)),
                reversed_ordinary_failures=int(np.count_nonzero(-ordinary != delta)),
                marked_failures=int(failure.sum()),
                writes_with_marked_failure=int(failure.any(axis=1).sum()),
                unchanged_with_nonzero_marked=int((failure & (delta == 0)).sum()),
                global_marked_failures=int(np.count_nonzero(signed.sum(axis=1))))


def example(info, signs, old, new, gain, marked):
    # First interior home-write returning to the same load with nonzero mark.
    mask = (old == new) & (marked.sum(axis=-1) != 0)
    hits = np.argwhere(mask[:-1])
    if not len(hits):
        return None
    t,i = map(int, hits[0])
    peers = info['partners'][i]
    winners = [None if g == 0 else i if g > 0 else j
               for j,g in zip(peers, gain[t,i], strict=True)]
    return dict(write=t+1, home=i, before=int(old[t,i]), after=int(new[t,i]),
                peers=peers, gains=gain[t,i].tolist(), gaining_homes=winners,
                signs=[None if j is None else int(signs[t,j]) for j in winners],
                marked=marked[t,i].tolist(), residual=int(-marked[t,i].sum()))


def trial(folder, manifest):
    info,tape,signs,receipts = read.receive(folder)
    if receipts != manifest['receipts'] or info['passes'] != manifest['writes']:
        raise ValueError('wrong receipt or stop')
    old, new, gain, marked = local(info, tape, signs)
    delta = new-old
    return dict(key=folder.name, sha=receipts[0]['active_sha256'],
                initial_excess=sum(info['initial_loads'])-len(info['faces']),
                all=counts(delta, gain, marked),
                interior=counts(delta[:-1], gain[:-1], marked[:-1]),
                witness=example(info, signs, old, new, gain, marked))


def run():
    data = (HERE/'manifest.json').read_bytes()
    manifest = json.loads(data)
    rows = []
    for level, seed in BOOKINGS:
        folder = HERE/'records'/f'L{level}-{seed}'
        rows.append(trial(folder, manifest[folder.name]))

    def totals(window):
        return {k:sum(row[window][k] for row in rows) for k in rows[0][window]}

    return dict(manifest_sha256=sha256(data).hexdigest(), all=totals('all'),
                interior=totals('interior'), trials=rows)


if __name__ == '__main__':
    result = run()
    (HERE/'continuity.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(result['interior'])
