"""Reciprocal work tests on the complete turns at opening 1486."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("cycles.py")))
D = C["D"]
LINKS = [(i, j) for i in D for j in D[i] if j in D]


def readings():
    assert len(LINKS) == 16 and all((j, i) in LINKS for i, j in LINKS)
    connected = {19}
    for _ in D:
        connected |= {v for u, v in LINKS if u in connected}
    assert connected == set(D)
    seen = {}
    panels = C["panel"]()
    assert [key for key, *_ in panels] == [
        [r, 0, 0, 0, 113, 118] for r in (False, True)
    ]
    for key, *rows in panels:
        rev = key[0]
        assert [row[0][1] for row in rows] == list(C["MENU"])
        for (u, x, v, y), start, *laps in rows:
            assert (u, v, x + y, len(laps)) == (3, 10, 1040, 104)
            assert start == [121, 122]
            words = {
                i: b"".join(bytes.fromhex(w[k]) for w, _ in laps)
                for k, i in enumerate(D)
            }
            for i, j in LINKS:
                sent = words[i].count(D[i].index(j))
                code = 3 + C["W"]["SLOTS"][rev, j].index(i)
                assert sent == words[j].count(code) > 0
            paid = {i: sum(w.count(k) for k in range(3)) for i, w in words.items()}
            n = {i: len(w) - paid[i] for i, w in words.items()}
            assert (n, paid) == C["predict"](x)
            assert seen.setdefault(x, (n, paid)) == (n, paid)
            if x in (317, 723):
                assert (words[19][:2], words[40][:2]) == (b"\x03\x01", b"\x03\x02")
                assert [r[0] for r in laps[0][1]] == [121, 120]
    return seen


def amplification(counts):
    # Fourth powers remove all roots. Both directions are present.
    a, b = counts[min(counts)], counts[max(counts)]
    g = {i: a[i] * b[i] for i in D}
    lower = max(Q(a[i] * b[j], b[i] * a[j]) for i, j in LINKS)
    assert lower == Q(a[3] * b[8], b[3] * a[8])
    assert lower == max(
        Q(g[i] * n[j] ** 2, g[j] * n[i] ** 2) for n in counts.values() for i, j in LINKS
    )
    return lower


def variable(data, donor):
    # Use the zero-baseline examples from CYCLES. Set Q = 1/I_d.
    n0 = C["predict"](520)[0]
    slopes = {i: Q(C["predict"](1040)[0][i], n0[i]) - 1 for i in D}
    sign = 1 if donor == 3 else -1
    b = sign * Q(145, 338)
    radii = {i: 2 + 2 * (sign - b) / (b - slopes[i]) for i in D}
    action = {}
    for x, (n, paid) in data.items():
        issues = paid[donor]
        net = issues - n[donor]
        mass = Q(39 * net, 20 * issues)
        lapse = {i: 1 - 2 * mass / radii[i] for i in D}  # squared
        assert min(lapse.values()) > 0
        prices = {i: 1 / (lapse[i] * issues**2) for i in D}  # squared
        action[x] = {}
        for i in D:
            gain = (1 - 2 / radii[i]) / n0[i]
            assert gain * n[i] == (1 + b * Q(x - 520, 520)) * lapse[i]
            action[x][i] = prices[i] * gain * n[i]
        assert all(prices[i] * lapse[i] == prices[j] * lapse[j] for i, j in LINKS)
    target = Q(29265, 41039) ** sign
    assert all(action[723][i] == target * action[317][i] for i in D)
    assert Q(29265, 41039) * Q(21, 19) ** 2 < 1


def check():
    data = readings()
    measured = amplification({x: n for x, (n, _) in data.items()})
    assert measured == Q(9358301, 3996945) > Q(12369, 10000) ** 4
    forecast = amplification({x: C["predict"](x)[0] for x in range(1041)})
    assert forecast == Q(5211, 1636) > Q(13359, 10000) ** 4
    assert Q(data[723][0][19], data[317][0][19]) == Q(1555, 1149)
    for donor in (3, 10):
        variable(data, donor)
    print("Fourth power of the largest required ratio, measured menu", measured)
    print("All integer splits by balance", forecast)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
