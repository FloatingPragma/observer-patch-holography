"""Loom's central Gauss reading from the three contacts of each home."""
from hashlib import sha256
import json

import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import chi2

from ..chime import sphere
from ..unison_dwell.read import receive
from ..unison_weave.continuity import endpoints
from .law import HERE, BOOKINGS

S = H = 1/3
ALPHA = 13/25


def design(info):
    """D maps edge readings to outward sums. Return a disjoint panel too."""
    slots, polarities = endpoints(info)
    n = len(slots)
    D = np.zeros((n, 3*n//2))
    D[np.arange(n)[:, None], slots] = polarities
    if np.any(D.sum(axis=0)) or np.any(abs(D).sum(axis=0) != 2):
        raise ValueError('not a two-sided contact')
    chosen, blocked = [], set()
    for i, neighbors in enumerate(info['partners']):
        if i not in blocked:
            chosen.append(i)
            blocked.update(neighbors)
    return D, chosen


def loops(info, D):
    """Opening loop orientation from the smallest home to its smaller ring neighbor."""
    slots = endpoints(info)[0]
    faces = np.asarray(info['faces'])
    C = np.zeros((D.shape[1], faces.max()+1))
    for k in range(C.shape[1]):
        ring = set(np.flatnonzero((faces == k).any(axis=1)))
        first = here = min(ring)
        prev = None
        for _ in range(len(ring)):
            peers = info['partners'][here]
            nxt = min((ring & set(peers)) - {prev})
            e = slots[here, peers.index(nxt)]
            C[e, k] = D[here, e]
            prev, here = here, nxt
        if here != first:
            raise ValueError('broken ring')
    if np.any(D@C) or np.any(abs(C).sum(axis=1) != 2):
        raise ValueError('bad orientation')
    return C


def observations(info, tape, signs):
    """Use both ends' before/after tuples and the gaining home's end sign."""
    D, chosen = design(info)
    T, n = signs.shape
    code = sphere._codes(info).reshape(n, T, 3).transpose(1, 0, 2).astype(int)
    old, new = code//27, code//3 % 3
    start = np.array(info['initial_loads'])
    q = old[:, :, 0] - start
    delta = new[:, :, -1] - old[:, :, 0]
    slots, side = endpoints(info)
    i, pos = np.where(side == 1)
    j = np.asarray(info['partners'])[i, pos]
    flux = np.zeros_like(tape['lo'])
    flux[:, slots[i, pos]] = (new-old)[:, i, pos]
    mark = np.zeros_like(flux)
    mark[:, slots[i, pos]] = np.where((new-old)[:, i, pos] > 0, signs[:, i], signs[:, j])
    if (np.any(flux[:, slots]*side != new-old) or np.any((flux != 0) & (mark == 0))
            or np.any(q != delta.cumsum(axis=0)-delta) or np.any(flux@D.T != delta)):
        raise ValueError('inconsistent source')
    opening = (tape['lo']+tape['hi'])/2
    closing = tape['close']
    z = (2*tape['rate'][:, :, 1]-3*tape['rate'][:, :, 3])/5
    C = loops(info, D)
    B = C*(6*H/abs(C).sum(axis=0))
    return D, chosen, flux, q, delta, flux*mark, opening, closing, z, B


def whiten(D):
    """Remove the vanishing total, then whiten spatial covariance DD^T."""
    B = D[:-1]
    chol = np.linalg.cholesky(B @ B.T)
    return solve_triangular(chol, np.eye(len(B)), lower=True)


def circulation(B, z, opening, closing, flux, marked):
    """Scores from the signed ring traces, independent of the charge subspace."""
    U, d, Vt = np.linalg.svd(B, full_matrices=False)
    if d[-1] > 1.e-10 or d[-2] < 1.e-10:
        raise ValueError('unexpected circulation dimension')
    U, d, Vt = U[:, :-1], d[:-1], Vt[:-1]
    u, y = (closing-opening)@U, z@Vt.T
    source = flux@U
    prev = np.zeros_like(source)
    prev[1:] = source[:-1]
    comp = np.stack([u+y*d, source, marked@U, prev], axis=-1)
    gain = np.sqrt(S/(2+ALPHA*d*d))
    values = (comp*gain[None, :, None]).reshape(-1, 4)
    gram = dict(n=len(values), gram=(values.T@values).tolist())

    # At each proposed force the projection direction uses only a combination
    # independent of that null's residual. No latent force estimate is needed.
    force = {}
    x = u-source
    for name, beta in [('nominal', 1), ('omit', 0), ('reverse', -1)]:
        r = x+beta*d*y
        direction = d*(y-ALPHA*beta*d*x/2)
        var = (2+ALPHA*(beta*d)**2)/S
        force[name] = dict(dot=float(np.sum(r*direction)),
                           variance=float(np.sum(var*direction**2)),
                           chi2=float(np.sum(r*r/var)))
    return gram, force


def panel(D, chosen, flux, q, delta, marked_flux, opening, closing, z, B):
    """Sufficient products in the fixed order reading, unit, marked, delayed."""
    W = whiten(D)
    def white(z):
        return z[:, :-1] @ W.T
    def gram(columns, scale, local):
        def flatten(col):
            out = white(col) if local is None else col[:, local]/np.sqrt(3)
            return out.ravel()
        matrix = np.column_stack([flatten(v) for v in columns])
        return dict(n=len(matrix), gram=(scale*(matrix.T@matrix)).tolist())
    a, b = opening@D.T, closing@D.T
    prev = np.zeros_like(delta)
    prev[1:] = delta[:-1]
    marked = marked_flux@D.T
    past_mark = marked.cumsum(axis=0)-marked
    pair = [np.vstack(p) for p in ((a, b), (q, q+delta),
                                    (past_mark, past_mark+marked), (q-prev, q))]
    diff = [b-a, delta, marked, prev]
    rows = {}
    for key, indices in [('home0', [0]), ('local', chosen), ('all', None)]:
        rows[key] = gram(pair, S, indices)
        rows[key+'_step'] = gram(diff, S/2, indices)
    cycle, force = circulation(B, z, opening, closing, flux, marked_flux)
    cut = rows['all_step']
    rows['cycle'] = cycle
    rows['edge'] = dict(n=cut['n']+cycle['n'],
                        gram=(np.array(cut['gram'])+np.array(cycle['gram'])).tolist())

    # The cut component uses no circulation model. Project the measured transfers.
    change = white(delta)
    norm2 = np.sum(change**2, axis=1)
    active = np.any(delta != 0, axis=1)
    prediction = np.sum(change*white(2*q+delta), axis=1)/12
    measured = np.sum(change*white(a+b), axis=1)/12
    var = norm2/(72*S)
    # Source first, before the loop kick. This calculation uses the chosen energy.
    impulse2 = float(np.sum(flux**2))
    projection = flux@B
    work = dict(source=float(np.sum(flux*opening)/6 + impulse2/12),
                source_var=impulse2/(36*S), self_term=impulse2/12,
                midpoint=float(np.sum(flux*(opening+closing))/12),
                midpoint_var=impulse2/(72*S),
                predicted_difference=float(-np.sum(projection*z)/12),
                difference_residual_var=float((2*impulse2+ALPHA*np.sum(projection**2))/(144*S)),
                cut_prediction=float(prediction.sum()), cut_read=float(measured.sum()),
                cut_var=float(var.sum()), active=int(active.sum()),
                cut_chi2=float(np.sum((prediction[active]-measured[active])**2/var[active])),
                cut_information=float(np.sum(prediction[active]**2/var[active])),
                cut_cross=float(np.sum(prediction[active]*measured[active]/var[active])))
    duplicate = opening[1:]-closing[:-1]
    return dict(cases=rows, work=work, force=force, duplicates=duplicate.size,
                duplicate_ss=float(np.sum(duplicate**2)))


def trial(key, manifest):
    info, tape, signs, receipts = receive(HERE/'records'/key)
    if (receipts != manifest[key]['receipts'] or
            (0 in info['final_loads'] and 2 in info['final_loads'])):
        raise ValueError('unexpected delivery')
    data = observations(info, tape, signs)
    D, chosen = data[:2]
    return dict(key=key, receipts=receipts, writes=len(signs), homes=len(D),
                local_homes=chosen, incidence_rank=len(D)-1,
                undetected_edge_modes=D.shape[1]-len(D)+1,
                **panel(*data))


def score(rows, name):
    n = sum(row['cases'][name]['n'] for row in rows)
    G = np.sum([row['cases'][name]['gram'] for row in rows], axis=0)
    def ss(coef):
        return float(coef@G@coef)
    residual = ss([1, -1, 0, 0])
    rivals = dict(no_source=[1, 0, 0, 0], reversed=[1, 1, 0, 0],
                  marked=[1, 0, -1, 0], delayed=[1, 0, 0, -1])
    out = dict(n=n, chi2=residual, reduced=residual/n, z_chi2=(residual-n)/np.sqrt(2*n),
               log_advantage={k:(ss(v)-residual)/2 for k,v in rivals.items()})
    if G[1, 1] > 0:
        out.update(gain=G[0, 1]/G[1, 1], se=1/np.sqrt(G[1, 1]))
    info = G[1:3, 1:3]
    rank = int(np.linalg.matrix_rank(info))
    out['two_source_rank'] = rank
    if rank == 2:
        cov = np.linalg.inv(info)
        out.update(joint_gain=(cov@G[1:3, 0]).tolist(), joint_se=np.sqrt(np.diag(cov)).tolist())
    return out


def summary(rows):
    work = {k:sum(r['work'][k] for r in rows) for k in rows[0]['work']}
    if work['cut_information']:
        work.update(gain=work['cut_cross']/work['cut_information'],
                    se=1/np.sqrt(work['cut_information']))
    forces = {}
    for key in rows[0]['force']:
        values = [row['force'][key] for row in rows]
        dot, var, ss = [sum(v[k] for v in values) for k in ('dot', 'variance', 'chi2')]
        count = sum(row['cases']['cycle']['n'] for row in rows)
        forces[key] = dict(n=count, z=dot/np.sqrt(var), reduced=ss/count,
                           z_chi2=(ss-count)/np.sqrt(2*count))
    n = sum(r['duplicates'] for r in rows)
    ss = sum(r['duplicate_ss'] for r in rows)
    precision = dict(n=n, s=2*n/ss, interval=(2*chi2.ppf([.025, .975], n)/ss).tolist()) if ss else None
    return dict(trials=[row['key'] for row in rows], precision=precision, work=work, force=forces,
                **{k:score(rows, k) for k in rows[0]['cases']})


def run():
    raw = (HERE/'manifest.json').read_bytes()
    manifest = json.loads(raw)
    train, held = ([trial(f'L{l}-{s}', manifest) for l,s in BOOKINGS if l == lev] for lev in (1,2))
    longest = max(held, key=lambda r:r['writes'])
    return dict(manifest_sha256=sha256(raw).hexdigest(), s=S, trials=train+held,
                train=summary(train), held=summary(held), longest=longest['key'],
                shorter=summary([row for row in held if row is not longest]))


if __name__ == '__main__':
    result = run()
    (HERE/'balance.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({key:result[key] for key in ('train','held','shorter')}, indent=2))
