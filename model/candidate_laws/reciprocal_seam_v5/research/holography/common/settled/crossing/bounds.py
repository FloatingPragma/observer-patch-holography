"""Independent interval replay. Diagonal electric terms belong to the individual links."""

import json
from functools import cache

from flint import acb, arb, ctx

from . import pulse as p


@cache
def phase(n):
    return acb(0, -arb(n) / 108).exp()


@cache
def block(n, m):
    rate = arb.pi() / 4
    diff = arb(n - m) / 216
    a = (rate**2 + diff**2).sqrt()
    sinc = a.sin() / a
    z = acb(0, -rate - arb(n + m) / 216).exp()
    return z * acb(a.cos(), -diff * sinc), z * acb(0, rate * sinc)


def evolve(t, road, live):
    vec = [acb(0) for _ in t.words]
    vec[0] = acb(1)
    rates = list(zip(*([int(x) ** 2 for x in f] for f in t.fluxes), strict=True))
    slots = (*p.SOURCE, road[-2:]) if live else (road[-2:],)
    coefficients = []
    for i, edge in enumerate(slots):
        cols = (
            [t.owners.index(site) for site in edge]
            if edge in p.SOURCE
            else [t.owners.index(road[-1])]
        )
        coefficients.append(
            [
                [sum(int(w[j] in labels) for j in cols) for w in t.words]
                for labels in ((4,), (0, 4))
            ]
        )
    layers = []
    for group in t.layers:
        inactive = [
            phase(sum(rate[j] for k, rate in enumerate(rates) if k not in group))
            for j in range(len(vec))
        ]
        transfers = []
        for k in group:
            pairs = []
            for j, permuted in enumerate(t.swaps[k]):
                l = int(permuted)
                n, m = rates[k][j], rates[k][l]
                z, v = (phase(n), acb(0)) if j == l else block(n, m)
                pairs.append((l, z, v))
            transfers.append(pairs)
        layers.append(
            (
                inactive,
                transfers,
                [i for i, e in enumerate(slots) if t.edges.index(e) in group],
            )
        )
    out = [[] for _ in slots]
    for _ in range(p.CLOCK):
        for inactive, transfers, measured in layers:
            vec = [x * y for x, y in zip(inactive, vec, strict=True)]
            for pairs in transfers:
                vec = [a * vec[j] + b * vec[k] for j, (k, a, b) in enumerate(pairs)]
            probs = [v.real * v.real + v.imag * v.imag for v in vec]
            assert abs(sum(probs) - 1) < arb("1e-31"), sum(probs)
            for i in measured:
                out[i].append(
                    [
                        sum(u * v for u, v in zip(row, probs, strict=True))
                        for row in coefficients[i]
                    ]
                )
    return out


def base(input, record):
    for j, frames in enumerate(input):
        for k, pair in enumerate(frames):
            for z, v in enumerate(pair):
                assert abs(v - arb(str(record[j][k][z][0]))) < arb("6e-12")


def assess(key, record, words, links):
    road = p.ROADS[key]
    bank = {}
    for i, h in enumerate(p.CABD):
        for k, r in enumerate([0, 4]):
            sector = p.launch(road, words, links, h, r)
            bank[i, k] = evolve(sector, road, True)
            base(bank[i, k], record["terminal_readings"][i][k])
    for observable in range(2):
        f = (
            sum((-1 if i < 2 else 1) * bank[i, 1][3][2][observable] for i in range(4))
            / 2
        )
        assert abs(f) > arb("1e-6")
    result = {2: [], 3: []}
    for j, n in enumerate(record["source_first"]):
        arms = [
            [
                sum(
                    bank[i, 1][j][t][0] - bank[i, 0][j][t][0]
                    for i in (2 * z, 2 * z + 1)
                )
                / 2
                for t in range(n - 1, n + 2)
            ]
            for z in range(2)
        ]
        assert all(v > arb("0.005") for arm in arms for v in arm)
        for k in (2, 3):
            d = [r - l for l, r in zip(*arms)][:k]
            fitted = [(r + l) / 2 for l, r in zip(*arms)][:k]
            mean = sum((n + t) * v for t, v in enumerate(fitted)) / sum(fitted)
            slope = sum((n + t - mean) * v for t, v in enumerate(d)) / sum(fitted)
            for measured, known in zip(
                (mean, slope), record["windows_mean_and_slope"][str(k)][j], strict=True
            ):
                assert abs(measured - arb(str(known))) < arb("6e-12")
            result[k].append(slope)
    return result


def verify():
    with ctx.workprec(208):
        words, links, _ = p.read()
        data = json.loads((p.HERE / "signals.json").read_text())
        a, b = [assess(k, data[k], words, links) for k in ("C", "D")]
        for k, threshold in [(2, "0.3649"), (3, "0.4513")]:
            r, s = a[k], b[k]
            assert r[0] > 0 and s[2] < 0 and r[1] > 0 and s[1] > 0
            normal = [r[i - 2] * s[i - 1] - r[i - 1] * s[i - 2] for i in range(3)]
            residual = (
                2 * abs(normal[0] - normal[2]) / (3 * sum(abs(v) for v in normal))
            )
            assert residual > arb(threshold)
            assert abs(
                residual
                - arb(str(data["linear_calibration"][str(k)]["minimum_max_error"]))
            ) < arb("6e-10")
        x, y = [
            evolve(p.launch(p.CONTROL, words, links, h, 3, False), p.CONTROL, False)[0]
            for h in (None, p.CONTROL[0])
        ]
        assert y[2][0] - x[2][0] > arb("0.062")
    phase.cache_clear()
    block.cache_clear()


if __name__ == "__main__":
    verify()
    print(
        "208-bit enclosures verified for both transverse responses and the calibration bounds."
    )
