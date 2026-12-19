"""Identify the post-read operations allowed by the conditional charge sign law."""
from concurrent.futures import ProcessPoolExecutor
import json

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from ..unison_loom import exchange_calibration as ec
from . import hand_memory as hm, rank


LIMIT = 24
MARKS = (-1, 1)


def hermitian(v, equal=False):
    """Coordinates of vv*. Omit the redundant last diagonal at equal block weight."""
    i, j = np.triu_indices(v.shape[-1], 1)
    pairs = v[..., i]*v[..., j].conj()
    diag = abs(v)**2
    if equal:
        diag = diag[..., :-1]
    return np.concatenate([diag, pairs.real, pairs.imag], axis=-1)


def orth(v, parity):
    """Four input components orthogonal to the tested plus ray."""
    return np.column_stack([(v[:, 0]-(-1j)**parity*v[:, 3])/np.sqrt(2),
                            v[:, 1], v[:, 2], v[:, 4]])


def indices(panel, mark, parity, limit):
    rows = panel.rows
    before, after = panel.pairs(mark)
    chosen = (rows["end"][before]%2 == parity) & (rows["write"][after] <= limit)
    before, after = before[chosen], after[chosen]
    first, = np.where((panel.previous < 0) & (rows["opening"] == mark) &
                      (rows["closing"] == mark) & (rows["end"]%2 == parity) &
                      (rows["write"] <= limit))
    return first, before, after


def designs(panel, mark, parity, limit=LIMIT):
    first, before, after = indices(panel, mark, parity, limit)
    x = panel.path @ hm.RESET
    y = hermitian(panel.effects()[after], equal=True)
    m = hermitian(orth(x[before], parity))
    return dict(first=hermitian(x[first], equal=True),
                plus=y*(abs(x[before] @ hm.PLUS[parity].conj())**2)[:, None],
                minus=(m[:, :, None]*y[:, None, :]).reshape(-1, 384))

def rotation():
    n = rank.direction(1, 1)
    z = acb(0, -arb.pi()/6)
    y = (z*(3+arb(5).sqrt())/2).exp()
    low = z.exp()
    result = acb_mat(5, 5)
    for i in range(3):
        for j in range(3):
            result[i, j] = low*int(i == j)+(1-low)*n[i]*n[j]
    for i in (3, 4):
        result[i, i] = y
    return result


def enclose(key, limit):
    """Exact binary opening reports. Round outwards through all link exponentials."""
    info, tape, signs = hm.cf.delivery(key)
    mesh = hm.reader.layout(info)
    words = hm.clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    ident = acb_mat(np.eye(5, dtype=int).tolist())
    source = acb_mat(5, 5)
    for i in range(5):
        source[i, i] = acb(0, 1)/3 if i < 3 else -acb(0, 1)/2
    field = [acb_mat(5, 5) for _ in mesh.port]
    free = rotation()
    hand = [ident]*mesh.n
    x, y = [], []
    for t in range(limit):
        turns = [rank.gate(p, tape["lo"][t, i], tape["hi"][t, i])
                 for i, p in enumerate(mesh.port)]
        if not t:
            links = turns.copy()
        hand = [free*u for u in hand]
        c = words[mesh.pair[:, 0], t, mesh.slot[:, 0]]
        gain = c//3 % 3-c//27
        move = (gain != 0) & ((c//27+c//9%3)%2 == 1)
        for group in mesh.visits:
            for e in group:
                i, j = mesh.pair[e]
                u, v = turns[e]*hand[i], ec.rank.adj(turns[e])*hand[j]
                if move[e]:
                    u, v = ec.rank.adj(links[e])*v, links[e]*u
                hand[i], hand[j] = u, v
        root = arb(2).sqrt()
        for h in np.flatnonzero(signs[t]):
            mat = hand[h]
            phase = acb(0, -1) if h%2 else 1
            x.append([(mat[i, 0]+mat[i, 3])/root for i in range(5)])
            y.append([((mat[0, i]+phase*mat[3, i])/root).conjugate() for i in range(5)])
            hand[h] = ident
        if t+1 < limit:
            ec.advance(mesh, links, field, gain, ident, source)
    return x, y


def coords(v, equal):
    pairs = [a*b.conjugate() for i, a in enumerate(v) for b in v[i+1:]]
    return [abs(a)**2 for a in (v[:4] if equal else v)] + [
        a.real for a in pairs]+[a.imag for a in pairs]


def tables(key, limit=LIMIT):
    panel = hm.panel(key)
    with ctx.workprec(400):
        x, y = enclose(key, limit)
    out = {}
    with ctx.workprec(96):
        root = arb(2).sqrt()
        for mark in MARKS:
            for parity in (0, 1):
                initial, before, after = indices(panel, mark, parity, limit)
                first = [coords(x[i], True) for i in initial]
                plus, minus = [], []
                phase = acb(0, -1) if parity else 1
                for i, j in zip(before, after, strict=True):
                    a, b, c, d, e = x[i]
                    likelihood = abs((a+phase*d)/root)**2
                    if not (likelihood > 0 and likelihood < 1):
                        raise ArithmeticError("an unreachable preparation")
                    basis = coords(y[j], True)
                    minus_ray = coords([(a-phase*d)/root, b, c, e], False)
                    plus.append([likelihood*t for t in basis])
                    minus.append([s*t for s in minus_ray for t in basis])
                out[mark, parity] = dict(first=first, plus=plus, minus=minus)
    return out


def certify(rows):
    """Verify a left inverse using a strict row-sum residual bound."""
    n = len(rows[0])
    a = arb_mat(rows)
    mid = np.array([[float(z.mid()) for z in row] for row in rows])
    left = arb_mat(np.linalg.pinv(mid).tolist())
    err = left*a-arb_mat(np.eye(n, dtype=int).tolist())
    residual = max(sum(abs(err[i, j]) for j in range(n)).upper() for i in range(n))
    if not residual < arb(1)/1000000:
        raise ArithmeticError("inconclusive rank")
    return dict(rows=len(rows), rank=n, residual=float(residual.upper()))


def report():
    keys = [k for k in hm.cf.bookings() if k.startswith("L2")]
    with ProcessPoolExecutor(max_workers=2) as pool:
        # Keep Arb objects local. Only rows of binary enclosures cross processes.
        matrices = list(pool.map(export, keys))
    result = {}
    with ctx.workprec(96):
        for group in matrices[0]:
            result[str(group)] = {}
            for name in matrices[0][group]:
                rows = [row for m in matrices for row in m[group][name]]
                a = [[arb(x, 1.e-14) for x in row] for row in rows]
                result[str(group)][name] = certify(a)
    return result


def export(key):
    out = tables(key)
    for parts in out.values():
        for name, entries in parts.items():
            data = [[float(v.mid()) for v in row] for row in entries]
            for row, approx in zip(entries, data, strict=True):
                if not all(abs(v-a) < arb(1.e-14) for v, a in zip(row, approx, strict=True)):
                    raise ArithmeticError("wide entry enclosure")
            parts[name] = data
    return out


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
