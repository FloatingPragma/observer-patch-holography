"""Can receivers learn the two endpoint coefficients without a metric?"""
import json
import numpy as np

from ..unison_dwell import read
from .law import HERE, BOOKINGS


def incidence(faces):
    f = np.asarray(faces)
    e = np.stack([f, np.roll(f,-1,axis=1)],axis=-1).reshape(-1,2)
    edges, counts = np.unique(np.sort(e,axis=1), axis=0, return_counts=True)
    if not np.all(counts==2):
        raise ValueError("incomplete surface")
    return edges


def moments(tape, edges):
    mid = (tape['lo'] + tape['hi']) / 2
    delta = tape['close'] - mid
    rate = tape['rate'][:,:,1][:,edges]
    # The next opening and previous closing measure the same position.
    # Each difference has variance 2/s, and the rate error has variance 1/(2s).
    rv = np.mean((mid[1:] - tape['close'][:-1])**2)/4
    gram = np.einsum('tei,tej->eij',rate,rate) - len(rate)*rv*np.eye(2)
    rhs = np.einsum('tei,te->ei',rate,delta)
    return gram, rhs, np.sum(delta**2), rv, delta.size


def estimate(stats):
    gram, rhs, *_ = stats
    floor = np.linalg.eigvalsh(gram).min()
    if floor <= 0:
        raise ValueError("unidentified endpoint pair")
    v = np.array([1.,-1.])
    common = np.sum(rhs@v)/np.sum(v@gram@v)
    pair = np.linalg.solve(gram,rhs[...,None])[...,0]
    return pair, np.broadcast_to(common*v,pair.shape), float(floor)


def risk(coeff, stats):
    gram, rhs, square, _, n = stats
    return float((square - 2*np.sum(coeff*rhs) +
                  np.einsum('ei,eij,ej->',coeff,gram,coeff))/n)


def audit(faces, edges, learned):
    # Only after estimation. Predictive scores are computed on other trials.
    from ..unison.round_screen import geometry, law as arc
    chart = geometry.chart(faces)
    assert np.array_equal(edges,chart.edges)
    reference = arc.H*read.matrices(chart)[0]
    rows = np.arange(len(edges))[:,None]
    operator = np.zeros_like(reference)
    operator[rows,edges] = learned
    def modes(a):
        return np.linalg.eigh(a.T@a)
    l, u = modes(operator)
    real, v = modes(reference)
    return reference[rows,edges], dict(
        relative_error=float(np.linalg.norm(operator-reference)/np.linalg.norm(reference)),
        wrong_orientation=int(np.sum(np.any(learned*[1,-1]<=0,axis=1))),
        ground_overlap=float(abs(u[:,0]@v[:,0])),
        first_triplet_cosines=np.linalg.svd(u[:,1:4].T@v[:,1:4],compute_uv=False).tolist(),
        first_five=l[:5].tolist(), round_five=real[:5].tolist())


def run():
    trials = {}
    for level, seed in BOOKINGS:
        if level != 2:
            continue
        label = f'L{level}-{seed}'
        info, tape, _, receipts = read.receive(HERE/'records'/label)
        if trials and info['faces']!=faces:
            raise ValueError('different incidence')
        faces = info['faces']
        edges = incidence(faces)
        trials[label] = (moments(tape,edges), info['passes'], receipts[0]['active_sha256'])
    name = max(trials, key=lambda k:trials[k][1])
    fit, uniform, floor = estimate(trials[name][0])
    reference, check = audit(faces,edges,fit)
    controls = dict(fitted=fit, uniform=uniform, round=reference, reversed=-fit, zero=fit*0)
    held = {}
    for k,(stat,t,sha) in trials.items():
        if k!=name:
            held[k]=dict(writes=t,sha=sha,rate_variance=float(stat[3]),
                         risk={key:risk(a,stat) for key,a in controls.items()})
    average = {key:sum(r['risk'][key]*r['writes'] for r in held.values()) /
               sum(r['writes'] for r in held.values()) for key in controls}
    return dict(fit=name, sha=trials[name][2], writes=trials[name][1], edges=len(fit),
                rate_variance=float(trials[name][0][3]), minimum_eigenvalue=floor,
                common=float(uniform[0,0]), audit=check, held=held, average=average,
                coefficients=fit.tolist())


if __name__ == '__main__':
    result = run()
    (HERE/'edges.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(result['audit'],result['average'])
    for k,r in result['held'].items():
        print(k,r['risk'])
