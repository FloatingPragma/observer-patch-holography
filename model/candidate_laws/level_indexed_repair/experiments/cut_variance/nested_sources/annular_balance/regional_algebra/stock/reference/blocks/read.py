"""Reconstruct slot grants, measured exposure directions and the stationarity test."""

from collections import Counter
from fractions import Fraction as F
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import log, prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WS = (7, 13, 15)


def parity(setting, mask):
    return (-1) ** ((setting & mask).bit_count())


def magnitude(ratio):
    return max(ratio, 1 / ratio)


def read_gzip(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def probabilities(slots, key):
    return {k: F(n, len(slots)) for k, n in Counter(map(key, slots)).items()}


def entropy(q):
    return -sum(float(p) * log(float(p)) for p in q.values())


def decode_setting(raw, sites, sink):
    net, pairs = Counter(), Counter()
    for h, book in raw.items():
        home = int(h)
        for word in bytes.fromhex(book):
            slot, payload = word & 7, word >> 3
            assert slot < 6
            if slot < 3:
                net[home] += 1
                dest = sites[home]["near"][slot]
                if dest != sink:
                    pairs[home, dest, payload] += 1
            else:
                net[home] -= 1
                pairs[sites[home]["priority"][slot - 3], home, payload] -= 1
    assert not any(pairs.values()) and all(n in (0, 1) for n in net.values())
    granted = {h for h, n in net.items() if n == 1}
    assert granted <= {0, 3, 9, 4, 6} and len(granted & {0, 3}) == 1
    mask = sum(1 << k for k, h in enumerate((9, 4, 6)) if h in granted)
    donor = int(3 in granted)
    return 2 * mask + donor


def check_marginals(slots):
    for a, c in combinations((1, 2, 4, 8), 2):
        pairs = probabilities(slots, lambda i: (bool(i & a), bool(i & c)))
        assert len(pairs) == 4 and set(pairs.values()) == {F(1, 4)}
    assert probabilities(slots, lambda i: i // 2) == dict.fromkeys(range(8), F(1, 8))
    assert probabilities(slots, lambda i: 1 + (i // 2).bit_count()) == {
        1: F(1, 8),
        2: F(3, 8),
        3: F(3, 8),
        4: F(1, 8),
    }


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions for receipt checks.")
    ann = next(p for p in HERE.parents if p.name == "annular_balance")
    fresh = HERE.parents[1] / "parity/fresh"
    reg = run_path(str(HERE / "acquire.py"))
    data = read_gzip(HERE / "books.json.gz")
    old = read_gzip(fresh / "books.json.gz")["1525"]
    assert (
        data["plan"]
        == sha256((HERE / "PLAN.md").read_bytes()).hexdigest()
        == reg["PLAN"]
    )
    assert data["warm"] == old["warm"] and not data["failures"]
    assert (
        data["warm"]["sha256"]
        == json.loads((fresh / "warm-manifest.json").read_text())["1525"]["rawSHA256"]
    )
    geo = read_gzip(ann.parents[1] / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    inside = list(
        run_path(str(ann.parents[1] / "shared/measure.py"))["rims"](sites, geo["sink"])
    )[3][0]
    expected = {(r["w"], r["v"], r["side"]): r["settings"] for r in reg["schedules"]()}

    # Recover each setting solely from its conserved local receipts, and compare
    # complete paired payload counts. The controller label stays hidden here.
    observed, classes = {}, {}
    for digest, raw in data["books"].items():
        assert sha256(reg["canonical"](raw)).hexdigest() == digest
        i = decode_setting(raw, sites, geo["sink"])
        mask, donor = divmod(i, 2)
        assert raw == old["arms"][f"{mask}/{3 * donor}"]["source"]
        observed[digest] = i
        classes[i] = tuple(raw.get(str(h), "") for h in sorted(inside))
    assert sorted(observed.values()) == list(range(16))
    stock = Counter(classes.values())

    blocks = {}
    for b in data["blocks"]:
        label = b["w"], b["v"], b["side"]
        slots = [observed[t] for t in b["receipts"]]
        assert label not in blocks and slots == b["settings"] == expected[label]
        assert set(slots) == set(range(16))
        # Independent recipe check using actual grants, without sharing schedule generation.
        w, v, side = label
        n = Counter(slots)
        for i in range(16):
            nominal = 1 + int(parity(i, w) > 0)
            assert n[i] == (2 * nominal + side * parity(i, v) if side else nominal)
        check_marginals(slots)
        blocks[label] = slots
    assert set(blocks) == set(expected) and sum(map(len, blocks.values())) == 936

    matrix = []
    for w in WS:
        base = blocks[w, 0, 0]
        cnt = Counter(map(classes.get, base))
        q0 = probabilities(base, classes.get)
        # The fixed distinct-record stock registers each history once.
        gap = sum(float(p) * log(float(p / (F(stock[c], 16)))) for c, p in q0.items())
        assert any(p != F(stock[c], 16) for c, p in q0.items()) and gap > 0
        row = []
        for v in WS:
            plus = probabilities(blocks[w, v, 1], classes.get)
            minus = probabilities(blocks[w, v, -1], classes.get)
            dq = {c: plus[c] - minus[c] for c in cnt}  # t+ - t- = 1
            assert all((plus[c] + minus[c]) / 2 == q0[c] for c in dq)
            num = {c: -24 * d for c, d in dq.items()}
            assert (
                all(x.denominator == 1 for x in num.values()) and sum(num.values()) == 0
            )
            ratio = prod(F(cnt[c]) ** int(n) for c, n in num.items())
            row.append(ratio)
            # Check by differentiating measured class probabilities directly.
            eps = F(1, 10000)
            slope = (
                entropy({c: q0[c] + eps * d for c, d in dq.items()})
                - entropy({c: q0[c] - eps * d for c, d in dq.items()})
            ) / (2 * float(eps))
            assert abs(slope - log(ratio) / 24) < 2e-8
        matrix.append(row)
        print(
            f"w={w}: exp(24 S') = {', '.join(map(str, row))}; distinct-stock deficit {gap:.9f} nats"
        )
    assert matrix == [
        [F(1, 80), F(20, 9), F(5, 9)],
        [F(1), F(1, 64), F(1)],
        [F(1, 4), F(1), F(1, 64)],
    ]
    factors = [
        magnitude(row[j]) / prod(magnitude(x) for k, x in enumerate(row) if k != j)
        for j, row in enumerate(matrix)
    ]
    assert factors == [20, 64, 16]
    print(
        f"All 936 counted slots; 16 distinct histories. Residual lower bound {log(min(factors)) / 72:.9f} nats per unit t."
    )


if __name__ == "__main__":
    main()
