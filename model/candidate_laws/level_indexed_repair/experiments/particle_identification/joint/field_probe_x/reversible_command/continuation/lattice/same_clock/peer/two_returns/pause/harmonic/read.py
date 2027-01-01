"""Two harmonics of the actual purchase record. Standard library, exact integers."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def archive(name, digest):
    raw = decompress((ROOT / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def records():
    """Yield buyer, release, eight measured changes, then 64 addressed pairs."""
    books = archive(
        "books.json.gz",
        "f9e2f99c56551fe117744ebf8a60c8326e8474ee79156c7ddf73e5b089b29773",
    )
    extra = archive(
        "bids.json.gz",
        "429d905f04e611f4305e0616d9160593e4f910195426469a54cef80d55df1648",
    )
    pulses = archive(
        "pause/pulses.json.gz",
        "40a4e5144b0b96d3aa02441ff7b2578cd39cbcdbbf2ef7945e021bacdcb7e794",
    )
    second = archive(
        "pause/second_bids.json.gz",
        "2b54e911764326e0d0f47c3e70727f29c0933cef5f66a77c2347d67809593b1a",
    )
    for lab, add, follow in zip(books, extra, pulses, strict=True):
        p, h, _, s, _, f, _ = lab["sites"]
        assert lab["sites"] == follow["sites"]
        inbound = lab["chart"][str(p)][1]
        assert inbound == follow["chart"][str(p)][1]
        cs, cf, ch = (3 + inbound.index(v) for v in (s, f, h))
        for k, arm in enumerate(("free", "F", "2", "Y")):
            if k == 2:
                bids = second[str(p)]
                run = follow["runs"][arm]
            else:
                run = lab["runs"][arm]
                bids = run["bills"] | add[arm]

            # Probe copies. No addresses enter the eight numbers.
            amounts = []
            for j in range(24, 33):
                requests = bids[str(j)]["requests"][0]
                bill = requests.count("1")
                assert requests == "0" * (360 - bill) + "1" * bill
                amounts.append(bill)
            changes = tuple(y - x for x, y in zip(amounts, amounts[1:]))

            # Separate unspent run. Check purchases and the later prediction.
            word = bytes.fromhex(run["words"][str(p)])
            groups = word.split(bytes(range(3)))[1:89]
            assert word.startswith(bytes(range(3))) and len(groups) == 88
            assert all(
                ch in g and len(g) == len(set(g)) and set(g) <= {cs, cf, ch}
                for g in groups
            )
            for j, total in enumerate(amounts, 24):
                stock = 321 - 3 * j + sum(map(len, groups[:j]))
                assert 1 <= stock <= 361 and total == 361 - stock
            pairs = tuple((int(cs in g), int(cf in g)) for g in groups[24:])
            yield p, k, changes, pairs


# Coefficients in 1, t, t², t³ for t = exp(-i pi/4), with t^4 = -1.
def fold(terms):
    out = [0] * 4
    for k, n in terms:
        out[k % 4] += n if k % 8 < 4 else -n
    return tuple(out)


def times(a, b):
    return fold((i + j, x * y) for i, x in enumerate(a) for j, y in enumerate(b))


def transform(b, frequency):
    return fold((j * frequency, x) for j, x in enumerate(b))


def cubic(b):
    return sum(x * x * b[(j + 1) % 8] for j, x in enumerate(b))


def correlation(b, c):
    """Eight initial products at each lag. c has at least sixteen observations."""
    return tuple(sum(x * c[j + lag] for j, x in enumerate(b)) for lag in range(9))


def decode(b):
    """Read the relative setting and start from eight full bill changes."""
    assert len(b) == 8 and set(b) <= {0, 1, 2}
    z, h = transform(b, 1), transform(b, 2)
    conjugate = transform(b, -1)
    power = times(z, conjugate)
    assert power == (3, -2, 0, 2)  # 3 - 2 sqrt(2), strictly positive.
    numerator = times(h, times(conjugate, conjugate))
    # Equate the normalized product to -1 + 2 i^(k+1) by cross multiplication.
    (k,) = (
        j
        for j in range(4)
        if numerator == times(power, fold(((0, -1), (-2 * (j + 1), 2))))
    )
    assert (cubic(b) - 5) % 4 == k
    (x,) = (j for j in range(8) if z == fold(((-j, -1), (1 - j, 1), (3 - j, -1))))
    return k, x


def thermal_control(b, corr):
    """Each Fourier level separately gives the measured operator products."""
    powers = [times(transform(b, r), transform(b, -r)) for r in range(8)]
    for levels in (tuple(range(8)), (0, 1, 2, 3, 4, 5, 6, 15)):
        # Energies in eighths. The second ladder raises one level a full turn.
        for m in levels:
            for lag, observed in enumerate(corr):
                numerator = fold(
                    ((m - n) * lag + j, value)
                    for n in levels
                    for j, value in enumerate(powers[(m - n) % 8])
                )
                assert numerator == (8 * observed, 0, 0, 0)


def check():
    values = {}
    pairsums = {}
    normalized = {}
    for p, setting, b, contacts in records():
        k, x = decode(b)
        assert (k, x) == (setting, {662994: 0, 1728332: 7}[p])
        assert values.setdefault(k, cubic(b)) == cubic(b)
        origin = b[-x:] + b[:-x]
        assert normalized.setdefault(k, origin) == origin
        for offset in range(8):
            shifted = b[offset:] + b[:offset]
            assert decode(shifted) == (k, (x + offset) % 8)
            assert cubic(shifted) == cubic(b)
            assert sum(shifted) == 7

        # The decoder has no access to the following separate records.
        for j, (slow, fast) in enumerate(contacts):
            assert slow == int("10010100"[(j + x) % 8])
            assert fast == int("1110"[(j + x + k) % 4])
            assert b[j % 8] == 2 - slow - fast
        costs = tuple(2 - s - f for s, f in contacts)
        corr = correlation(b, costs)
        assert pairsums.setdefault(k, corr) == corr
        for j in range(8, 49, 8):
            assert correlation(costs[j : j + 8], costs[j:]) == corr
        assert corr[8] == corr[0]
        assert transform(corr[:8], 1) == (3, -2, 0, 2)
        assert all(transform(corr[:8], r) != (0, 0, 0, 0) for r in range(8))
        assert sum((x - y) ** 2 for x, y in zip(costs, costs[8:])) == 0
        thermal_control(b, corr)
    assert normalized[2] == normalized[0][:1] + normalized[0][:0:-1]
    assert len(set(pairsums.values())) == 3
    assert pairsums[0] == pairsums[2] == (9, 5, 5, 7, 6, 7, 5, 5, 9)
    result = tuple(values[i] for i in range(4))
    assert result == (5, 6, 7, 4)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
