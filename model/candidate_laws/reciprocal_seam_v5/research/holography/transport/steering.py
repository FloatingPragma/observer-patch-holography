"""Certify lower bounds on the observed phase response with real and complex balls."""

from flint import acb, arb, arb_mat, ctx

from ....base.release import Sector


def gates(sector):
    """Factor each matched exponential into commuting pairs plus the inactive price."""
    g = arb.pi() / 4
    for active in sector.layers:
        blocks = []
        for edge in active:
            block = []
            for i, j in enumerate(sector.swaps[edge].tolist()):
                if i > j:
                    continue
                a = arb(sector.fluxes[i][edge] ** 2) / 108
                if i == j:
                    block.append((i, i, acb(0, -a).exp(), 0, 0))
                    continue
                b = arb(sector.fluxes[j][edge] ** 2) / 108
                d = (a - b) / 2
                r = (g * g + d * d).sqrt()
                common = acb(0, -g - (a + b) / 2).exp()
                s = r.sin() / r
                block.append((i, j, common * acb(r.cos(), -d * s),
                              common * acb(0, g * s), common * acb(r.cos(), d * s)))
            blocks.append(block)
        idle = []
        for i, fields in enumerate(sector.fluxes):
            e = sum(f * f for k, f in enumerate(fields) if k not in active)
            idle.append((i, i, acb(0, -arb(e) / 108).exp(), 0, 0))
        yield blocks + [idle]


def sweep(v, blocks):
    v = v.copy()
    for block in blocks:
        for i, j, a, b, d in block:
            if i == j:
                v[i] *= a
            else:
                x, y = v[i], v[j]
                v[i], v[j] = a * x + b * y, b * x + d * y
    return v


def responses(edges, word, fields, timings):
    """Column j differentiates the terminal distribution in the negative phase at j."""
    sector = Sector(edges, dict(enumerate(word)), fields)
    indices = [w.index(5) for w in sector.words]
    blocks = [block for step in gates(sector) for block in step]
    free = [[acb(1)] + [acb(0)] * (len(indices) - 1)]
    for _ in range(max(a + b for a, b in timings)):
        free.append(sweep(free[-1], blocks))
    n = len(word)
    for a, b in timings:
        matrix = arb_mat(n, n)
        for j in range(n):
            col = [acb(0, 1) * z if i == j else acb(0)
                   for i, z in zip(indices, free[a], strict=True)]
            for _ in range(b):
                col = sweep(col, blocks)
            for i, z, dz in zip(indices, free[a + b], col, strict=True):
                matrix[i, j] += 2 * (z.conjugate() * dz).real
        yield matrix


def minors(response, margin):
    """Leading minors on e_i - e_last after subtracting the stated multiple of I."""
    n = response.nrows()
    basis = arb_mat([[int(i == j) - int(i == n - 1) for j in range(n - 1)]
                     for i in range(n)])
    compressed = basis.transpose() * response * basis
    shifted = (compressed + compressed.transpose()) / 2 - margin * (basis.transpose() * basis)
    return [arb_mat([[shifted[i, j] for j in range(k)] for i in range(k)]).det()
            for k in range(1, n)]


def certify(edges, openings, verify):
    """Test strict inequalities, without relying on signs of approximate eigenvalues."""
    with ctx.workprec(160):
        mix = arb_mat(5, 5)
        for (word, fields), weight in openings.items():
            endpoint = not any(fields) and word.index(5) in (0, 4)
            timing = [(3, 1), (8, 1)]
            matrices = list(responses(edges, word, fields, timing))
            mix += matrices[0] * weight
            if endpoint:
                distinct = matrices[-1]
                like = [1 if i == 2 else i for i in word]
                equal, = responses(edges, like, fields, [(8, 1)])
                for name, response in (("distinct", distinct), ("equal", equal),
                                       ("antisymmetric", 2 * distinct - equal)):
                    verify(word, name, response, minors(response, arb(2) / 100))
        mix /= sum(openings.values())
        verify(None, "natural", mix, minors(mix, arb(3) / 100))


def check_readings(edges, entry, marks):
    """Enclose all probabilities used for steering by one ordinary detector question."""
    word = entry["word"]
    sector = Sector(edges, dict(enumerate(word)), entry["fields"])
    sites = [w.index(5) for w in sector.words]
    with ctx.workprec(192):
        steps = list(gates(sector))
        free = [[acb(1)] + [acb(0)] * (len(sites) - 1)]
        for j in range(28):
            free.append(sweep(free[-1], steps[j % len(steps)]))

        def verify(t, home, end, recorded):
            yes = [z if i == home else acb(0) for i, z in zip(sites, free[t], strict=True)]
            for j in range(t, end):
                yes = sweep(yes, steps[j % len(steps)])
            p = [arb(0)] * len(word)
            for site, a, b in zip(sites, yes, free[end], strict=True):
                p[site] += abs(a) ** 2 + abs(b - a) ** 2
            for expected, value in zip(p, recorded, strict=True):
                if not abs(expected - arb(str(value))) < arb("6e-11"):
                    raise ValueError("Reading outside the numerical allowance")

        for (t, home), row in zip(((0, -1), *marks), entry["readings"], strict=True):
            verify(t, home, 28, row)
        for t, home, row in entry["front"]:
            verify(t, home, t + 3, row)
