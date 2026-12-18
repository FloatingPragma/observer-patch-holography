"""Interval certificate for the initial panel, using the recorded binary64 inputs."""
import json
import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from ..chime import sphere
from ..unison_dwell.read import receive
from ..unison_loom import reader
from .clock import HERE


def real(x):
    a, b = float(x).as_integer_ratio()
    return arb(a)/b


def direction(port, sign):
    g = (1+sign*arb(5).sqrt())/2
    v = {0: (0, 1, g), 1: (1, g, 0), 5: (g, 0, 1)}[port]
    return [a/(1+g*g).sqrt() for a in v]


def gate(port, lo, hi):
    n = direction(port, 1)
    u, v, w = direction(port, -1)
    x, y, z = n
    cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    imaginary = acb(0, 1)
    phase = (imaginary*(real(lo)-real(hi))/arb(12).sqrt()).exp()
    unit = acb_mat(np.eye(5, dtype=int).tolist())
    for i in range(3):
        for j in range(3):
            p = (int(i == j)-n[i]*n[j]-imaginary*cross[i][j])/2
            unit[i, j] += (phase-1)*p
    q = [[1+w, u-imaginary*v], [u+imaginary*v, 1-w]]
    for i in range(2):
        for j in range(2):
            unit[3+i, 3+j] += (phase.conjugate()-1)*q[i][j]/2
    return unit


def minor(info, tape, signs):
    """No outcome selection. First six triggered addresses in ascending order."""
    mesh = reader.layout(info)
    words = sphere._codes(info).reshape(mesh.n, -1, 3)[:, 0].astype(int)
    ends = np.flatnonzero(signs[0])[:6]
    n = direction(1, 1)
    prep = acb_mat([[n[i]*n[0], int(i == 0)-n[i]*n[0], 0] for i in range(3)]
                   + [[0, 0, 1], [0, 0, 0]])
    address = np.arange(mesh.n)
    operators = []
    # Pull each endpoint back to the opening along its recorded transfers.
    for edges in mesh.visits[::-1]:
        i, j = mesh.pair[edges].T
        c = words[i, mesh.slot[edges, 0]]
        swaps = (c//27 != c//3 % 3) & ((c//27+c//9 % 3) % 2 == 1)
        lookup = {h: (e, a, b, swap) for e, a, b, swap in zip(edges, i, j, swaps)
                  for h in (a, b)}
        layer = {}
        for end in ends:
            here = address[end]
            if here not in lookup:
                continue
            e, a, b, swap = lookup[here]
            u = gate(mesh.port[e], tape['lo'][0, e], tape['hi'][0, e])
            if swap:
                address[end] = b if here == a else a
            if address[end] == b:
                u = u.conjugate().transpose()
            # On this first write the link equals the opening turn.
            layer[end] = u*u if swap else u
        operators.append(layer)
    matrix = []
    for end in ends:
        word = prep
        for layer in operators[::-1]:
            if end in layer:
                word = layer[end]*word
        proj = acb(0, -1) if end % 2 else acb(1)
        a, b, c = [(word[0, j]+proj*word[3, j])/2 for j in range(3)]
        q = [2*a.conjugate()*b, 2*a.conjugate()*c, 2*b.conjugate()*c]
        matrix.append([w.real for w in q]+[w.imag for w in q])
    return ends.tolist(), arb_mat(matrix)


def certify(key, receipt):
    info, tape, signs, got = receive(HERE/'records'/key)
    if receipt != got:
        raise ValueError('wrong receiver')
    with ctx.workprec(192):
        rows, m = minor(info, tape, signs)
        det = m.det()
        if not abs(det) > arb(10)**(-18):
            raise ArithmeticError((key, str(det)))
        return dict(homes=rows, determinant=det.str(18))


if __name__ == '__main__':
    out = {key: certify(key, row['receipts'])
           for key, row in json.loads((HERE/'manifest.json').read_bytes()).items()}
    (HERE/'rank.json').write_text(json.dumps(out, indent=2)+'\n')
    print(out)
