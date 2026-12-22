"""A phase-order prediction for every prepared pulse in the two angular bands."""

from itertools import permutations, product
import json
from flint import acb, acb_mat, arb, ctx

IM = acb(0, 1)


def direction(j, ratio):
    v = [(0, 1, ratio), (1, ratio, 0), None, None, None, (ratio, 0, 1)][j]
    return [x / (1 + ratio * ratio).sqrt() for x in v]


def generator(j):
    n = direction(j, (1 + arb(5).sqrt()) / 2)
    u, v, w = direction(j, (1 - arb(5).sqrt()) / 2)
    x, y, z = n
    cross = [[0, -z, y], [z, 0, -x], [-y, x, 0]]
    h = acb_mat(5, 5)
    for a, b in product(range(3), repeat=2):
        h[a, b] = (int(a == b) - n[a] * n[b] - IM * cross[a][b]) / 2
    h[3, 3] = -(1 + w) / 2
    h[4, 4] = -(1 - w) / 2
    h[3, 4] = -(u - IM * v) / 2
    h[4, 3] = -(u + IM * v) / 2
    return h


def turn(rate=1):
    # Port 1 and its opposite sum to the tangent projector on the triplet.
    r = (1 + arb(5).sqrt()) / 2
    n = direction(1, r)
    g = acb_mat(5, 5)
    for a, b in product(range(3), repeat=2):
        g[a, b] = int(a == b) - n[a] * n[b]
    g[3, 3] = r + 1
    g[4, 4] = r + 1
    return (g * (-IM * arb.pi() * rate / 6)).exp()


def bounds():
    with ctx.workprec(112):
        spin = turn()
        ports = [generator(j) for j in (5, 1, 0)]
        psi = acb_mat([[1], [0], [0], [1], [0]]) * (1 / arb(2).sqrt())
        # Six half-widths 0.005, plus the first three turns of size ≤1e−6.
        loss = 2 * (6 * arb(5) / 1000 + 3 * arb(1) / 1000000)
        results = {}
        for q in (-1, 1):
            moves = {
                (j, t, bit): (h * (IM * q * (arb.pi() / t + bit * arb(5) / 1000))).exp()
                for j, h in enumerate(ports)
                for t in (4, 2)
                for bit in (-1, 1)
            }
            for order in permutations(range(3)):
                values = []
                for side in product((-1, 1), repeat=6):
                    state = spin * spin * psi
                    for i in order:
                        state = moves[i, 4, side[i]] * state

                    def probability(s):
                        y = spin * state
                        for j in (0, 2, 1) if q * s > 0 else (1, 2, 0):
                            y = moves[j, 2, side[3 + j]] * y
                        return abs((psi.transpose() * y)[0, 0]) ** 2

                    d = probability(-1) - probability(1) - loss
                    if not d > 0:
                        raise ArithmeticError("not separated")
                    values.append(int((10000 * d).lower().floor().unique_fmpz()))
                results[f"{q}:" + "".join(map(str, order))] = min(values)
        return dict(precision=112, boxes=12 * 64, lower_in_units_of_1e_minus4=results)


if __name__ == "__main__":
    print(json.dumps(bounds(), indent=1))
