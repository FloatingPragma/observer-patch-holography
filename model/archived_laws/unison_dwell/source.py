"""Which rate records resolve the same transfers used in the four-outcome count?"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.special import ndtr

from ..chime import memory
from ..unison.round_screen import geometry, law, receive
from . import counter, motif, read
from .law import busy


def paths(log, flow):
    """Recover the signed impulses from *terminal* changes only, at the lower ID."""
    slots = memory.chart(log)[2]
    inside, outside = np.zeros_like(flow), np.zeros_like(flow)
    selected = list(motif.motifs(log))
    for item in selected:
        for k, target in enumerate((inside, outside)):
            i, j = item["homes"][2*k:2*k+2]
            edge = slots[i, log["neighbors"][i].index(j)]
            code = item["event_codes"][1+k]
            delta = (code//3 % 3 - code//27) * (1 if i < j else -1)
            if delta != flow[edge] or abs(delta) != item["moved"][k]:
                raise ValueError("mismatched terminal transfer")
            target[edge] = delta
    return len(selected), inside, outside


def first_covariance(G, m2):
    K = G.T @ G + m2*np.eye(G.shape[1])
    return ((1.5+1/(2*law.S))*np.eye(len(K))
            + 1.5*(law.H/2)**2*(K@K) + law.S/4*K)


def probability(mu, cov):
    threshold = 2/np.sqrt(2*law.S)
    sd = np.sqrt(np.diag(cov))
    return ndtr((mu-threshold)/sd) + ndtr((-mu-threshold)/sd)


def comparison(y, mu, u, cov, later):
    # Compare y ~ N(mu + (beta-1)*u, cov) with beta=0,1,-1.
    w = np.linalg.solve(cov, u)
    score = float(w @ (y-mu+u))
    info = float(w @ u)
    row = dict(information=info, numerator=score, full_vs_omit_nats=score-info/2,
               full_vs_invert_nats=2*score)
    if later:
        active = u != 0
        row['on_touched_corners'] = dict(
            corners=int(active.sum()), observed=int(busy(y)[active].sum()),
            expected=float(probability(mu, cov)[active].sum()),
            omitted=float(probability(mu-u, cov)[active].sum()),
            inverted=float(probability(mu-2*u, cov)[active].sum()))
    return row


def read_stock(log, y, flow, G, cov):
    """Fit one unrestricted coefficient per outside contact, including zero moves."""
    slots = memory.chart(log)[2]
    labels, indices = [], []
    for item in motif.motifs(log):
        i,j = item['homes'][2:]
        indices.append(slots[i, log['neighbors'][i].index(j)])
        labels.append(item['group'])
    if not indices:
        return None
    B = G[indices].T
    other = flow.copy()
    other[indices] = 0
    residual = y-other@G
    white = np.linalg.solve(cov, B)
    gram = B.T@white
    if np.linalg.matrix_rank(gram) != len(indices):
        raise ValueError("outside transfers unresolved")
    noise = np.linalg.inv(gram)
    z = noise @ (white.T @ residual)
    J = flow[indices]
    groups = {}
    for name in ['pooled', *motif.CLASSES]:
        mask = np.ones(len(J), bool) if name=='pooled' else np.array(labels)==name
        m = J[mask]
        u = z[mask]
        C = noise[np.ix_(mask,mask)]
        variance = float(m@C@m)
        groups[name] = dict(n=len(m), moves=int(m@m), signed=float(m@u),
                            variance=variance, square=float(u@u-np.trace(C)),
                            square_variance=2*float(np.sum(C**2))+4*variance)
    return dict(edges=[int(i) for i in indices], labels=labels, transfers=J.tolist(),
                estimates=z.tolist(), covariance=noise.tolist(), groups=groups)


def summarize_stock(rows):
    out = {}
    for group in ['pooled', *motif.CLASSES]:
        cells = [r['stock']['groups'][group] for r in rows if r.get('stock')]
        def total(key):
            return sum(cell[key] for cell in cells)
        n = total('n')
        if not n:
            continue
        k = 2*motif.LN2/n
        out[group] = dict(n=n, moves=total('moves'), load_nats=k*total('moves'),
                          cross_nats=k*total('signed'), cross_sd=k*np.sqrt(total('variance')),
                          square_nats=k*total('square'), square_sd=k*np.sqrt(total('square_variance')))
    return out


def reverse_control(log, tape, c):
    """Algebraic alternative. This is neither a new run nor a forged delivery."""
    original = {k:v for k,v in tape.items() if k!='lab'}
    other = dict(lo=-tape["hi"], hi=-tape["lo"], close=-tape["close"], rate=-tape["rate"])
    if not np.array_equal(receive.loads(log, original), receive.loads(log, other)):
        raise ValueError("changed split")
    x = tape['rate'][:,:,1]
    if not np.array_equal(counter.replay(c,x), counter.replay(c,-x)):
        raise ValueError("changed exposure")
    return dict(equal_contrasts=tape["lo"].size, equal_shares=x.size,
                reversed_nonzero_rates=int(np.count_nonzero(x)))


def trial(folder):
    log, tape, _, receipts = read.receive(folder)
    if (0 in log["final_loads"] and 2 in log["final_loads"]) or tape['rate'][:, :, 3].any():
        raise ValueError("unexpected preparation")
    rate = tape["rate"][:, :, 1]
    result = dict(key=folder.name, receipts=receipts, writes=len(rate))
    if not len(rate):
        return result
    flow = receive.loads(log, {k:v for k,v in tape.items() if k != 'lab'})[0]
    c = geometry.chart(log["faces"])
    G, m2 = read.matrices(c)
    n, inside, outside = paths(log, flow)
    mu = flow @ G
    cov = first_covariance(G, m2)
    # Only if a second active write exists is the busy bit itself delivered.
    later = len(rate)>1
    if later and not np.array_equal(busy(rate[0])[log['faces']], tape['lab'][1]):
        raise ValueError("wrong busy decision")
    if tape["lab"][0].any():
        raise ValueError("wrong initial share")
    models = dict(outside=outside, inside=inside, both=inside+outside, all_edges=flow)
    result.update(paths=n, reversal=reverse_control(log,tape,c),
                  stock=read_stock(log, rate[0], flow, G, cov), tests={
        name:dict(moves=int(np.count_nonzero(mask)),
                  **comparison(rate[0], mu, mask@G, cov, later))
        for name, mask in models.items()})
    return result


def combine(rows):
    tests = {}
    for name in ('outside', 'inside', 'both', 'all_edges'):
        subset = [r['tests'][name] for r in rows if 'tests' in r]
        total = {k:sum(c[k] for c in subset) for k in
                 ('moves','information','numerator','full_vs_omit_nats','full_vs_invert_nats')}
        info = total['information']
        if info > 0:
            beta = total['numerator']/info
            radius = 1.959963984540054/np.sqrt(info)
            total.update(gain=beta, interval_95=[beta-radius, beta+radius])
        busy_rows = [c['on_touched_corners'] for c in subset if 'on_touched_corners' in c]
        total['on_touched_corners'] = {k:sum(c[k] for c in busy_rows) for k in
                                       ('corners','observed','expected','omitted','inverted')}
        tests[name] = total
    return tests


def report(root):
    rows = [trial(root/f'L{l}-{s}') for l,s in counter.FRESH]
    return dict(law="Counter, no launch, first rate", runs=rows, combined=combine(rows),
                stock_nats=summarize_stock(rows))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path)
    print(json.dumps(report(ap.parse_args().root), indent=2, allow_nan=False))
