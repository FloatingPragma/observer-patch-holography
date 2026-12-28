"""Read the incoming answers in isolation, then check the native and analytic controls."""

from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent


def controls():
    charts = json.loads((HERE / "charts.json").read_text())
    for d in (2, 3):
        chart = charts[str(d)]
        sources = chart["sources"]
        assert len(sources) == d + 2
        for a, b in combinations(sources, 2):
            assert (a[0] - b[0]) ** 2 < sum((x - y) ** 2 for x, y in zip(a[1:], b[1:]))
        assert set(map(int, chart["witnesses"])) == set(range(1 << len(sources)))
        for mask, event in chart["witnesses"].items():
            actual = 0
            for i, origin in enumerate(sources):
                dt = event[0] - origin[0]
                rr = sum((x - y) ** 2 for x, y in zip(event[1:], origin[1:]))
                assert dt < 0 or dt**2 != rr
                if dt >= 0 and dt**2 >= rr:
                    actual |= 1 << i
            assert actual == int(mask)
        print(
            f"Flat {d}+1 chart, {len(sources)} asynchronous sources, "
            f"all {len(chart['witnesses'])} incidence patterns."
        )


def read_reply(record):
    words = bytes.fromhex(record)
    incoming = [(i, w >> 3) for i, w in enumerate(words, 1) if 3 <= w % 8 <= 5]
    replies = [(i, packet & 6) for i, packet in incoming if packet & 6]
    if not replies:
        return None, len(incoming)
    assert len(replies) == 1 and replies[0][0] == len(words)
    assert replies[0][1] in (2, 4)
    return replies[0][1] == 2, len(incoming)


def received(cases):
    # Each case is addressed only by remote home and local entry. The decoder
    # sees the collector's native incoming packets and the five source settings.
    masks, credits = [], []
    for answers in cases:
        assert len(answers) == 5
        mask = 0
        for i, arm in enumerate(answers):
            reply, credit = read_reply(arm)
            assert reply is not None
            mask |= int(reply) << i
            credits.append(credit)
        masks.append(mask)
    return masks, credits


def retained(words):
    bits = 0
    for w in words:
        if 3 <= w % 8 <= 5:
            bits |= w >> 3
    return bits


def books():
    data = json.loads(gzip.decompress((HERE / "collector-books.json.gz").read_bytes()))
    cases = data["cases"]
    assert (data["level"], data["seed"], data["collector"]) == (3, 1477, 7)
    cuts = [(c["reporter"], c["entry"]) for c in cases]
    assert len(cuts) == len(set(cuts)) == 32
    assert cuts == sorted(cuts)
    assert data["collector"] not in {u for u, _ in cuts} | set(data["sources"])
    masks, credits = received(
        [[arm["collector"] for arm in c["answers"]] for c in cases]
    )
    assert sorted(masks) == list(range(32))
    for c, mask in zip(cases, masks):
        ordinary = bytes.fromhex(c["original"])
        assert len(ordinary) == c["entry"] and ordinary[-1] % 8 >= 3
        assert retained(ordinary) == mask
        for bit, arm in enumerate(c["answers"]):
            remote = bytes.fromhex(arm["remote"])
            assert len(remote) == c["entry"]
            for ordinary_word, partial_word in zip(ordinary, remote):
                assert ordinary_word % 8 == partial_word % 8
                assert ((ordinary_word >> (3 + bit)) & 1) == partial_word >> 3
    for blank in data["blanks"]:
        ans, _ = read_reply(blank["collector"])
        assert ans is None and len(bytes.fromhex(blank["collector"])) >= 800
    print(
        f"Observer 7 received 160 replies on credits {min(credits)}–{max(credits)}; "
        f"32 different received patterns at {len(set(u for u, _ in cuts))} reporting sites; two blanks."
    )


def curvature_control():
    # Box [-1,1]^3, conformal factor 1+a product_j (1-x_j^2)^4 at late times.
    def integral(k):
        n = 4 * k
        return sum(Q(2 * (-1) ** j * comb(n, j), 2 * j + 1) for j in range(n + 1))

    before = Q(8)
    for a in (Q(-1, 4), Q(1, 4)):
        after = sum(comb(3, k) * a**k * integral(k) ** 3 for k in range(4))
        scalar = 144 * a / (1 + a) ** 3

        # A late null ray running in x crosses a curvature sign change.
        def null_ricci(x):
            b = (1 - x * x) ** 4
            db = -8 * x * (1 - x * x) ** 3
            ddb = -8 * (1 - x * x) ** 3 + 48 * x * x * (1 - x * x) ** 2
            omega = 1 + a * b
            return 4 * (a * db / omega) ** 2 - 2 * a * ddb / omega

        assert null_ricci(Q(0)) * null_ricci(Q(3, 4)) < 0
        pulse_ratio = 1 / (1 + a)
        assert (before < after) == (a > 0)
        assert pulse_ratio in (Q(4, 3), Q(4, 5))
        print(
            f"a={a}; late volume {float(after):.6f} (early 8), "
            f"late central curvature {scalar}, held-clock period ratio {pulse_ratio}."
        )


if __name__ == "__main__":
    controls()
    books()
    curvature_control()
