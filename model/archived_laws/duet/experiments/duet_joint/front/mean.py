"""Infinite stop average by projection onto polynomials in a six by six matrix."""

from flint import arb, arb_mat, ctx
from .read import ADJ, distance


def mean(site, deposit, label, w):
    if not w or not deposit:
        return arb(1) / 20
    with ctx.workprec(256):
        dist = distance(site).tolist()
        p = [
            ((arb(5).sqrt() - 3) / 32 - arb(label + deposit * (i == site)) / 64).exp()
            for i in range(20)
        ]
        x = arb_mat(100, 1)
        v = arb_mat(100, 6)
        for i, row in enumerate(ADJ.tolist()):
            prices = [p[i] ** 2 * p[j] / (3 * (p[i] + p[j])) for j in row]
            odd = (p[i] * w / 128) ** 2
            weights = [*prices, 1 - sum(prices) - odd, odd]
            for k, value in enumerate(weights):
                v[i * 5 + k, dist[i]] = (value / dist.count(dist[i])).sqrt()
            x[5 * i + 4, 0] = 1 / arb(20).sqrt()
        sv = arb_mat(100, 6)
        adj = ADJ.tolist()
        for i, row in enumerate(adj):
            for k, j in enumerate(row):
                sv[5 * i + k, dist[j]] = v[5 * j + adj[j].index(i), dist[j]]
            sv[5 * i + 3, dist[i]] = v[5 * i + 3, dist[i]]
            sv[5 * i + 4, dist[i]] = -v[5 * i + 4, dist[i]]
        M = v.transpose() * sv
        ident = arb_mat([[int(i == j) for j in range(6)] for i in range(6)])
        powers = [ident]
        for _ in range(10):
            powers.append(powers[-1] * M)
        gram = arb_mat([[powers[i + j].trace() for i in range(6)] for j in range(6)])

        def local(a):
            return arb_mat(
                [[a[5 * site + i, j] for j in range(a.ncols())] for i in range(5)]
            )

        def diagonal(a):
            u = local(a)
            c = u.transpose() * u
            rhs = arb_mat([[(c * m).trace()] for m in powers[:6]])
            coefficients = gram.solve(rhs)
            return sum(
                (powers[i] * coefficients[i, 0] for i in range(6)), arb_mat(6, 6)
            )

        z = v.transpose() * x
        t = (ident - M).solve(z)
        rem = local(x - (v - sv) * t)
        a = (ident + M).solve(z)
        rot = diagonal(v + sv) * a + diagonal(v - sv) * t
        return (rem.transpose() * rem)[0, 0] + (t.transpose() * rot)[0, 0] / 2
