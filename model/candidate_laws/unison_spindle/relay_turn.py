"""Move a compensated decision to its two loops, then test its first interaction."""
import json

import numpy as np

from ..chime import ports
from ..unison_loom import connection as cn
from . import round_trip as rt
from .clock import HERE


def prepare(info, p):
    mesh = cn.Mesh(info)
    C = p['C']
    B = 6*C/abs(C).sum(axis=0)
    m = p['mesh']
    if not np.array_equal(mesh.ends, m.pair):
        raise ValueError('different edge numbering')
    base = p['base'].astype(float)
    base[p['k']-1, p['edges']] += .5
    base[p['k'], p['edges']] -= .5
    return mesh, B, base


def gradient(mesh, u, angle):
    """Insert the central phase on the completed ring before differentiating."""
    loops = np.empty((mesh.size, 5, 5), complex)
    total = np.zeros_like(u)
    multiplier = np.exp(angle[:, None, None]*np.diag(cn.Y)[None, :, None])
    for corners, ids, reverse in mesh.rings:
        v = u[ids]
        v[reverse] = cn.adj(v[reverse])
        length = ids.shape[1]
        w = v[:, 0]
        for k in range(1, length):
            w = v[:, k] @ w
        w = w*multiplier[corners]
        loops[corners] = w
        for k in range(length):
            nxt = v[:, k] @ w @ cn.adj(v[:, k])
            term = np.where(reverse[:, k, None, None], -nxt, w)
            np.add.at(total, ids[:, k], (6/length)*term)
            w = nxt
    g = (total-cn.adj(total))/2
    g -= np.eye(5)*g.trace(axis1=1, axis2=2)[:, None, None]/5
    return cn.channels(loops), g


def odd_part(r, theta):
    """Half the change on exchanging the two decisions before further evolution."""
    d3 = (r[:, 0]+1j*r[:, 1])*(-np.expm1(-2j*theta/3))
    d2 = (r[:, 2]+1j*r[:, 3])*(-np.expm1(1j*theta))
    return (2*d3.imag-3*d2.imag)/10


def twisted(p, setup, sent, reply, *, select=(0, 1, 2), delay=0, replace=0.,
            incoming=False, restore=False):
    mesh, B, base = setup
    z = rt.inputs(p, sent, reply)[0]
    port = p['mesh'].port
    c = np.expm1(1j*z[:, None, None])
    link = np.eye(5)+c*ports.P[port]+c.conj()*ports.Q[port]
    links = [link]
    if replace:
        other = rt.inputs(p, 7-sent, reply)[0]
        d = np.expm1(1j*other[:, None, None])
        links.append(np.eye(5)+d*ports.P[port]+d.conj()*ports.Q[port])
    fields = [np.zeros_like(link) for _ in links]
    tags = np.isin(np.arange(3), select)
    start = p['k']+delay*tags
    step = (rt.WORDS[reply]-.5)*cn.H
    rates, closes, odd = [], [], []
    pending = None
    for t, gain in enumerate(base):
        theta = ((start <= t)*step) @ p['C'][p['edges']]
        values = [gradient(mesh, u, theta) for u in links]
        rates.append(values[0][0])
        if pending is not None:
            values[0][1][:] -= pending[:, None, None]*cn.Y
            if len(values) == 2:
                values[1][1][:] += pending[:, None, None]*cn.Y
            pending = None
        active = p['ends'][tags & (start == t)].ravel()
        if len(active):
            if incoming:
                parts = np.array([(2*r[active, 1]-3*r[active, 3])/5 for r, _ in values])
            else:
                parts = np.array([odd_part(r[active], theta[active]) for r, _ in values])
            odd.append((active, parts))
            if replace:
                # Each changed term is a circulation in the central direction.
                change = replace*(B[:, active] @ (parts[1]-parts[0]))
                values[0][1][:] += change[:, None, None]*cn.Y
                values[1][1][:] -= change[:, None, None]*cn.Y
                if restore:
                    pending = change
        for j, (_, grad) in enumerate(values):
            links[j], fields[j] = mesh.step(links[j], fields[j], gain, grad)
        closes.append(cn.central(fields[0]))
        if t == max(start) and len(links) == 2:
            links.pop()
            fields.pop()
    return np.array(rates), np.array(closes), odd


def contrast(y, ref, other):
    delta = ref-other
    expected = float(np.sum(delta**2)/6)
    return dict(gain=float(np.sum((y-(ref+other)/2)*delta)/3), expected=expected)


def trial(info, p, tape):
    setup = prepare(info, p)
    a, b = p['sent'], p['returned']
    observed = rt.local(p, tape['rate'][:rt.END], tape['close'][:rt.END])
    raw, closing = rt.predict(p['mesh'], *rt.inputs(p, a, b))
    direct = rt.local(p, raw, closing)
    loop, close, _ = twisted(p, setup, a, b)
    ref = rt.local(p, loop, close)
    error = max(float(np.max(abs(loop-raw))), float(np.max(abs(ref-direct))))
    if error > 1.e-6:
        raise ArithmeticError('rephasing failed')
    select = (p['k'][:, None], p['ends'])
    incoming = []
    for candidate in range(8):
        z, gains = rt.inputs(p, candidate, b)
        predicted = rt.predict(p['mesh'], z, gains[:max(p['k'])+1])[0]
        incoming.append(predicted[select])
    at = rt.score(tape['rate'][select], np.array(incoming), a)
    controls = {}
    for label, options in [('average', dict(replace=.5)), ('reverse', dict(replace=1.))]+[
            (f'delay_{k}', dict(delay=k)) for k in (1, 2, 4, 8)]:
        cases = {}
        for name, chosen in [('all', (0, 1, 2)), ('first', (0,)), ('second', (1,)), ('third', (2,))]:
            rate, field, _ = twisted(p, setup, a, b, select=chosen, **options)
            other = rt.local(p, rate, field)
            onset = min(int(p['k'][j]+p['inward'][j].min()) for j in chosen)
            if not np.array_equal(other[:onset], ref[:onset]):
                raise ArithmeticError('change before return')
            cases[name] = contrast(observed, ref, other)
        controls[label] = cases
    return dict(error=error, relays=at, controls=controls)


def report():
    book = json.loads((HERE/'manifest.json').read_bytes())
    histories = {}
    for key, v in book.items():
        info, tape, _ = rt.receive(key, v['receipts'])
        _, p = rt.prepare(info, tape['lo']-tape['hi'])
        if p:
            histories[key] = trial(info, p, tape)
    rows = list(histories.values())
    totals = {name: {f: sum(r['controls'][name]['all'][f] for r in rows) for f in ('expected', 'gain')}
              for name in rows[0]['controls']}
    return dict(histories=histories, simultaneous=totals, exposure=rt.pool([r['relays'] for r in rows]))


if __name__ == '__main__':
    out = report()
    (HERE/'relay_turn.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    print(out['simultaneous'], out['exposure'])
