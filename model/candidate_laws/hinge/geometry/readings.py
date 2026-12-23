"""Causal forecasts and service-invariant balance from signed receipts. No metric input."""

from fractions import Fraction as F
import json
from sympy.polys.matrices import DomainMatrix
from sympy import GF
from .packets import lanes, mean, books, load


def fit(early):
    # initial parity data fix two even and two odd amplitudes
    m0, m1, m2, m3 = early
    a = (9 * m2 + 3 * m0) / 10
    b = (9 * m3 - 3 * m1) / 20
    return ((a, b), (m0 - a, m1 - b))


def forecast(coeff):
    m = []
    for r, (a, b) in zip((1, 6), coeff, strict=True):
        c = F(18 - 4 * r, 9)
        z = [a, b, c * a / 2, (1 + c) * b]
        for t in range(4, 9):
            z.append(c * z[t - 2] - z[t - 4])
        m.append(z)
    return [x + y for x, y in zip(*m, strict=True)]


def predict(prefix):
    # Packet one carries the neighbor deposit times its transmitted sign.
    assert len(prefix) == 5 and all(prefix[1])
    m = [mean(row) for row in prefix]
    origin = forecast(fit(m[:4]))
    assert m == origin[:5]
    output = list(prefix)
    peers = []
    for k in range(3):
        signed = [prefix[1][k]] + [
            (prefix[i + 1][k] - 2 * m[i - 1] + prefix[i - 1][k]) / 2 for i in (1, 2, 3)
        ]
        peers.append(forecast(fit(signed)))
    for i in range(4, 8):
        output.append(
            tuple(
                2 * peers[k][i] + 2 * origin[i - 1] - output[i - 1][k] for k in range(3)
            )
        )
        assert mean(output[-1]) == origin[i + 1]
    return output


def power(row, t):
    return [(x - y) ** 2 for x, y in zip(row[t + 1], row[t], strict=True)]


def rank(matrix):
    return DomainMatrix.from_list(matrix, GF(1009)).rank()


def energies(z):
    assert len(z) == 4
    result = []
    for c, d in ((F(14, 9), F(-2, 3)), (F(-2, 3), F(14, 9))):
        x, y = [(z[i] + z[i + 2] - d * z[i + 1]) / (c - d) for i in (0, 1)]
        result.append((x * x + y * y - c * x * y) / (1 - c * c / 4))
    return tuple(result)


def measured():
    """Use the issued signs to check transport, then check each reciprocal word."""
    raw, table = load()
    for tag in ("321/signed", "881/signed"):
        case = raw["cases"][tag]
        assert case["prefix"] == 4061
        local = books(table, case["pages"][:case["prefix"]])
        data = [lanes(book, h, 6, 8) for h, book in enumerate(local)]
        for h, (nbr, signs, rx, tx, clock) in enumerate(data):
            for k, j in enumerate(nbr):
                r = data[j][0].index(h)
                assert signs[k] == -data[j][1][r]
                for t in range(1, 9):
                    assert rx[t][k] == data[j][3][t][r]
                    assert tx[t][k] == -signs[k] * (2 * mean(rx[t-1]) - rx[t-1][k])
        yield tag, local, data


def audit():
    main = []
    for key, bl, data in measured():
        lanes60 = {}
        rows = []
        total = [F(0)] * 8
        for h, book in enumerate(bl):
            nbr, s, rx, tx, clock = data[h]
            # Read prefix from first four arrivals per link. Do not decode copied words.
            pre = book[: clock[4]]
            words = {i: [] for i in nbr}
            for k in range(clock[0], len(pre), 6):
                (i, j), _ = pre[k]
                if j != h or len(words[i]) == 4:
                    continue
                n = 0
                for (a, b), ((port, sign),) in pre[k : k + 6]:
                    assert (a, b) == (i, h)
                    n = 12 * n + sign * port
                words[i].append(F(n, 3 ** (1 + len(words[i]))))
            assert all(len(x) == 4 for x in words.values())
            prefix = [rx[0]] + list(zip(*words.values(), strict=True))
            assert prefix == rx[:5]
            y = predict(prefix)
            assert y == rx
            # Two clocks for the conditional tidal integral. Neither converts
            # uncalibrated readings to a proper interval.
            z = list(map(mean, rx))
            predicted = forecast(fit(z[:4]))
            assert predicted == z
            changes = [(z[i+1] - z[i]) ** 2 for i in range(3, 8)]
            by_tick = sum(changes)
            by_page = sum(d / (clock[i+1] - clock[i]) for i, d in enumerate(changes, 3))
            assert 0 < by_page < by_tick
            # Only incoming means, with the deposit withheld until comparison.
            parity = 25 * sum(energies(z[2::2]))
            assert parity.denominator == 1 and (parity - 3) % 2 == (z[0] - 3) % 2
            matrix = []
            for t in range(8):
                val = power(rx, t)
                total[t] += sum(val)
                for k, i in enumerate(nbr):
                    lanes60[h, i, t] = val[k]
                if t < 7:
                    equation = val + [-x for x in power(tx, t + 1)]
                    assert sum(equation) == 0
                    scaled = [x * 9 ** (t + 2) for x in equation]
                    assert all(x.denominator == 1 for x in scaled)
                    if t > 0:
                        matrix.append(list(map(int, scaled)))
            assert rank(matrix[:5]) == 5 and sum(matrix[5]) == 0
            bound = sum(sum(power(y, t)) for t in range(4, 8))
            assert bound > 0
            rows.append(
                dict(
                    home=h,
                    cut=clock[4],
                    peers=nbr,
                    page_clock=clock,
                    means=list(map(str, z)),
                    mean_tick_bound=str(by_tick),
                    mean_page_bound=str(by_page),
                    endpoint_parity=int((parity - 3) % 2),
                    rank=5,
                    residual=sum(matrix[5]),
                    three_lane_bound=str(bound),
                )
            )
        assert len(rows) == 20 and len(set(total)) == 1
        edges = sorted((i, j) for i, j, t in lanes60 if t == 0)
        matrix = []
        ranks = []
        for t in range(3):
            for h in range(20):
                row = [
                    (lanes60[i, j, t] * (i == h) - lanes60[i, j, t + 1] * (j == h))
                    * 9 ** (t + 2)
                    for i, j in edges
                ]
                assert all(x.denominator == 1 for x in row) and sum(row) == 0
                matrix.append(list(map(int, row)))
            ranks.append(rank(matrix))
        assert ranks[-1] == 59
        main.append(dict(key=key, weights_ranks=ranks, total=str(total[0]), rows=rows))
    assert len(main) == 2 and all(result["total"] == "1512" for result in main)
    assert main[0]["rows"][0]["mean_tick_bound"] == "773629789/4782969"
    assert main[0]["rows"][0]["mean_page_bound"] == "9578184847/2238429492"
    return main


if __name__ == "__main__":
    assert __debug__
    for result in audit():
        print(result["key"], result["weights_ranks"], result["total"])
        print(json.dumps(result["rows"][0], indent=2))
