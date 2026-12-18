"""Sequential comparison of fresh allocation words with next-loop readings."""
import json
import numpy as np
from scipy.special import logsumexp

from .phase_records import HERE, group

SLOPES = np.array([.001, .002, .004, .008, .016])
SEEDS = (8281, 8293)


def allocate(mesh, stock, words):
    """Complete just the indicated visit list, independently on each row."""
    work = np.broadcast_to(stock, (len(words), len(stock))).copy()
    gain = np.zeros(words.shape, dtype=int)
    for edges in mesh.visits:
        i, j = mesh.pair[edges].T
        total = work[:, i] + work[:, j]
        left = (total+words[:, edges])//2
        gain[:, edges] = left-work[:, i]
        work[:, i], work[:, j] = left, total-left
    return work, gain


def draws(d, t, seed, count=128, selected=None):
    # Independent simulation streams for inference, unrelated to the law seeds.
    rng = np.random.default_rng([seed, *d.key.encode(), t])
    words = rng.integers(2, size=(count, len(d.C)), dtype=np.uint8)
    words[0] = d.offers[t]
    if selected is not None:
        words[:, ~selected] = words[0, ~selected]
    stock, gain = allocate(d.mesh, d.stock[t], words)
    keep = (stock.min(1) == 0) & (stock.max(1) == 2)
    if not (keep[0] and np.array_equal(gain[0], d.gains[t])
            and np.array_equal(stock[0], d.stock[t+1])):
        raise ValueError("replay changed the recorded appointment")
    return gain[keep]


def weights(d, t):
    """Use no electric reading affected by the current allocations."""
    def response(k):
        prior = (d.close[k-1]+d.opening[k])/2 if k else np.zeros(d.mesh.corners)
        z = d.doublet[k+1]*d.doublet[k].conj()*np.exp(1j*prior/6)
        u = d.triplet[k+1]*d.triplet[k].conj()*np.exp(-1j*prior/9)
        return -z.imag, 2*u.imag/3-z.imag
    doublet, both = response(t)
    before = response(t-1)[1]
    home = np.zeros_like(both)
    home[d.local] = both[d.local]
    return {'both': both, 'doublet': doublet, 'before': before, 'home': home}


def factors(scores):
    logw = scores[:, :, None]*SLOPES
    return logw[0]-logsumexp(logw, axis=0)+np.log(len(scores))


def run(d, seed):
    result = []
    for t in range(1, len(d.stock)-1):
        w = weights(d, t)
        j = draws(d, t, seed)
        scores = j @ (d.C @ np.stack(list(w.values()), axis=1))
        result.append(dict(key=d.key, launch=t+1, valid=len(j),
                           scores=dict(zip(w, factors(scores).tolist()))))
    return result


def summarize(rows):
    summary = {}
    for tag in rows[0]['scores']:
        x = np.array([r['scores'][tag] for r in rows])
        s = x.sum(axis=0)
        summary[tag] = dict(log_e=float(logsumexp(s)-np.log(len(s))), by_slope=s.tolist())
    return summary


def panels(rows):
    keys = sorted(set(r['key'] for r in rows))
    result = {'all': rows, 'through24': [r for r in rows if r['launch'] < 24],
              'after24': [r for r in rows if r['launch'] >= 24],
              'omit_longest': [r for r in rows if r['key'] != keys[0]]}
    result.update({k: [r for r in rows if r['key'] == k] for k in keys})
    return {name: summarize(values) for name, values in result.items() if values}


def compare():
    out = {}
    for level in [1, 2]:
        series = group(level)
        for seed in SEEDS:
            rows = [r for d in series for r in run(d, seed)]
            out[f'L{level}-{seed}'] = dict(panels=panels(rows), intervals=len(rows),
                                          retained=[r['valid'] for r in rows])
    return out


if __name__ == '__main__':
    doc = compare()
    (HERE/'phase_choice.json').write_text(json.dumps(doc, indent=2, allow_nan=False)+'\n')
    for key, result in doc.items():
        print(key, result['intervals'])
        for tag, stats in result['panels'].items():
            print(tag, [round(x['log_e'], 3) for x in stats.values()])
