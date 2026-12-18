"""Transfer the four quiet writes test to the actual Loom hand measurements."""
import json

import numpy as np

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_weave import response
from ..unison_weave.law import PLUS, TEST, setup
from ..unison import versions
from .reader import S, replay
from .law import HERE, BOOKINGS
from .score import WINDOW


def adj(a):
    return a.conj().swapaxes(-2, -1)


def prefix_minimum(angles, port):
    # Shape (paths, 4, 3) in each originating home's appointment order.
    n = len(port)
    block = np.tile(np.eye(5, dtype=complex), (n,1,1))
    derivatives = []
    for k in range(12):
        p = port[:, k%3]
        derivatives.append((adj(block) @ ports.H[p] @ block).reshape(n, 25))
        c = np.expm1(1j*angles[:, k//3, k%3])[:, None, None]
        block = (np.eye(5)+c*ports.P[p]+c.conj()*ports.Q[p]) @ block
    jac = np.stack(derivatives, axis=1)
    return np.linalg.svd(np.concatenate([jac.real, jac.imag], axis=2), compute_uv=False)[:, -1]


def design(info, tape, mask):
    """Build the earlier ray and pull the detector through subsequent link crossings."""
    delta = (tape['lo']-tape['hi'])[:WINDOW]/2
    decoder = replay(info, dict(lo=delta, hi=-delta), mask, stop=WINDOW, report=True)
    visits, pairs, edge, port = setup(info)
    n = len(visits)
    slots = np.zeros((n, 3), int)
    direction = np.zeros_like(slots)
    for (a, b), e in zip(pairs, edge, strict=True):
        for i,j,d in ((a,b,1),(b,a,-1)):
            k = visits[i].index(j)
            slots[i,k] = e
            direction[i,k] = d
    z = delta*np.sqrt(S)
    local = z[:, slots]*direction
    codes = sphere._codes(info).reshape(n,info['passes'],3).astype(int)
    age = np.zeros(n, int)
    unit = np.eye(5, dtype=complex)
    # From opening or reset to the cut, then from the cut to the measurement.
    acc = np.tile(unit,(n,1,1))
    ray = np.zeros((n,5), complex)
    first = np.zeros(n, int)
    origin = np.arange(n)
    fields = {k: [] for k in ('x','y','last','parity','write','end','start','origin','exchanged')}
    for t, links in enumerate(decoder['U']):
        acc[:,3:] *= np.exp(-1j*versions.THETA)
        age += 1
        moved = np.zeros(n, bool)
        for (a,b), e in zip(pairs, edge, strict=True):
            g = ports.pulse(int(port[e]), z[t,e])
            acc[a] = g @ acc[a]
            acc[b] = adj(g) @ acc[b]
            c = codes[a,t,visits[a].index(b)]
            if (c//27 + c//9 % 3)%2 and c//27 != c//3 % 3:
                acc[[a,b]] = [adj(links[e])@acc[b], links[e]@acc[a]]
                for array in (age, ray, first, origin):
                    array[[a,b]] = array[[b,a]]
                moved[[a,b]] = True
        ask = mask[t]
        if np.any(moved & ~ask):
            raise ValueError('crossing without measurement')
        for i in np.flatnonzero(ask & (age >= 5)):
            values = [ray[i].copy(), adj(acc[i])@TEST[i%2], acc[i]@ray[i],
                      i%2, t, i, first[i], origin[i], moved[i]]
            for f, v in zip(fields, values, strict=True):
                fields[f].append(v)
        cut = (age == 4) & ~ask
        ray[cut] = acc[cut] @ PLUS
        acc[ask | cut] = unit
        age[ask] = 0
        first[ask] = t+1
        origin[ask] = np.flatnonzero(ask)
    data = {k: np.asarray(v) for k,v in fields.items()}
    if not len(data['end']):
        return None
    times = data['start'][:, None]+np.arange(4)
    homes = data['origin']
    sv = prefix_minimum(local[times, homes[:,None]], port[slots[homes]])
    p, jac, mix = response.response(data['x'], data['y'])
    np.testing.assert_allclose(p, decoder['prob'][data['write'], data['end']], atol=2e-10, rtol=0)
    return dict(data, sv=sv, p=p, J=jac, mix=mix)


def run():
    table = {}
    for l,s in BOOKINGS:
        key = f'L{l}-{s}'
        info, tape, signs, _ = receive(HERE/'records'/key)
        data = design(info, tape, signs!=0)
        if data is not None:
            data['obs'] = signs[data['write'], data['end']]>0
        table[key] = (l, len(signs), data)
    longest = max(table, key=lambda k: table[k][1])
    result = dict(counts={k: 0 if v is None else len(v['obs']) for k,(_,_,v) in table.items()},
                  omit=longest)
    for name, level in [('L1',1), ('L2',2), ('shorter',2)]:
        parts = [v for k,(l,_,v) in table.items() if l==level and v is not None
                 and (name!='shorter' or k!=longest)]
        t = {k:np.concatenate([v[k] for v in parts]) for k in parts[0]}
        result[name] = {label:response.summarize(t, mask)
                        for label,mask in [('all',t['end']>=0), ('crossing',t['exchanged'])]}
    return result


if __name__=='__main__':
    out = run()
    (HERE/'gauge.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(out['counts'])
    for k in ('L1','L2','shorter'):
        for key,v in out[k].items():
            print(k,key,v['n'],v['rank'],v['terminal_rank'],v['prefix_minimum'],
                  v['singular_values'][-1],min(v['twirl_loss']),min(v['weaker_of_two_displacements']))
