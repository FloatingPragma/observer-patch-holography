"""Certify the first two even responses for every allowed five- and six-port circuit."""

from itertools import product

from flint import acb, acb_mat, arb, ctx


def projectors():
    """Triplet and doublet rays for the three ports in unison_weave.law.FACE."""
    def vectors(g):
        a, b = 1/(1+g*g).sqrt(), g/(1+g*g).sqrt()
        return {0:(0, a, b), 1:(a, b, 0), 5:(b, 0, a)}

    t = vectors((1+arb(5).sqrt())/2)
    d = vectors((1-arb(5).sqrt())/2)
    p, q = {}, {}
    for port, n in t.items():
        x, y, z = n
        cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
        p[port] = acb_mat([[acb(int(i == j)-n[i]*n[j], -cross[i][j])/2
                            for j in range(3)] for i in range(3)])
        u, v, w = d[port]
        q[port] = acb_mat([[1+w, acb(u, -v)], [acb(u, v), 1-w]])/2
    return p, q


def coefficients(word, rays):
    """Trace coefficients of the product of I-P + zP, in traversal order."""
    n = rays[word[0]].nrows()
    identity = acb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    parts = [identity]
    for port in word:
        projected = [rays[port]*x for x in parts]
        parts = [x-y for x, y in zip(parts, projected, strict=True)] + [acb_mat(n, n)]
        for j, p in enumerate(projected):
            parts[j+1] += p
    return [sum(x[j, j].real for j in range(n)) for x in parts]


def response(word, rays):
    """Mean and standardized second and fourth Hermite responses in one block."""
    c = coefficients(word, rays)
    w = [a*(-arb(k)/2).exp() for k, a in enumerate(c)]
    return [sum(w), -sum(a*k**2 for k, a in enumerate(w))/(len(word)*arb(2).sqrt()),
            sum(a*k**4 for k, a in enumerate(w))/(len(word)**2*arb(24).sqrt())]


def shared(word, rays):
    """Second Hermite response to one shared edge, one entry per position."""
    n = rays[word[0]].nrows()
    identity = acb_mat([[int(i == j) for j in range(n)] for i in range(n)])
    a = (-arb(1)/2).exp()
    out = []
    for marked in range(len(word)):
        acc = identity
        for i, port in enumerate(word):
            p = rays[port]
            f = p*a if i == marked else identity+p*(a-1)
            acc = f*acc
        out.append(-sum(acc[j, j].real for j in range(n))/arb(2).sqrt())
    return out


def certify():
    """Include all allowed circuits, including ones absent from the Level 2 layout."""
    with ctx.workprec(128):
        p, q = projectors()
        counts = {}
        for m in (5, 6):
            count = 0
            for word in product((0, 1, 5), repeat=m):
                if any(word[i] == word[i-1] for i in range(m)):
                    continue
                _, a, c = response(word, p)
                _, b, d = response(word, q)
                det = a*d-b*c
                if not (det > arb('0.03533') and det < arb('0.0572')):
                    raise ArithmeticError((word, det))
                norm2 = a*a+b*b+c*c+d*d
                if not det*det > arb('0.056')**2*norm2:
                    raise ArithmeticError('smaller singular value lacks a bound')
                # The local response has detector rows and input columns.
                u, v = shared(word, p), shared(word, q)
                for left, right in ((d, -c), (-b, a)):
                    if not abs(left)+abs(right) < 19*det:
                        raise ArithmeticError('local inverse too large')
                    row = sum(abs(left*x+right*y) for x, y in zip(u, v, strict=True))
                    if not row < arb('2.21')*det:
                        raise ArithmeticError('adjacent response too large')
                count += 1
            counts[m] = count
        if not arb('2.21')*(1+1/(5*arb(12).sqrt()))/5 < arb('0.47'):
            raise ArithmeticError('loss of contraction')
        return counts


if __name__ == '__main__':
    print(certify())
