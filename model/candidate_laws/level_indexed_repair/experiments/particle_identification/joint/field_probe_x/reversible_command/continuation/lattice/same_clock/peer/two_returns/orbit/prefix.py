"""Challenge a price clock with Y's matched payment history on two copies."""

from collections import Counter
from itertools import accumulate, product
from pathlib import Path
from runpy import run_path

READ = run_path(str(Path(__file__).with_name("read.py")))


def events(lab, key):
    *_, f, y = lab["sites"]
    chart = lab["chart"]
    words = lab["runs"][key]["words"]
    a, b = (bytes.fromhex(words[str(u)]) for u in (f, y))
    out = [i for i, k in enumerate(a, 1) if k == chart[str(f)][0].index(y)]
    inc = [i for i, k in enumerate(a, 1) if k == 3 + chart[str(f)][1].index(y)]
    return a, b, out, inc, chart[str(y)][0].index(f)


def projection(pair):
    """Shared Y dates and positive transit on this pair alone, with unequal prices."""
    prices = (4, 4, 4, 12, 4, 4)

    def dates(w):
        return [0, *accumulate(prices[k] for k in w)]

    calendars = [dates(v[0]) for v in pair]
    current = -4
    paid = received = reply = 0
    for c in pair[0][1][:152]:
        if c >= 3:
            arrival = [d[v[2][received]] for d, v in zip(calendars, pair, strict=True)]
            if received == 0:
                assert arrival[0] == arrival[1]
            current = max(current, max(arrival)) + 1
            received += 1
        else:
            current += 1
            paid += 1
            if c == pair[0][-1]:
                assert all(
                    current < d[v[3][reply]]
                    for d, v in zip(calendars, pair, strict=True)
                )
                reply += 1
    assert paid + received == 152


def check():
    counts = Counter()
    for site, (free, odd) in enumerate(
        zip(READ["archive"]("books"), READ["archive"]("odd"), strict=True)
    ):
        assert free["sites"] == odd["sites"]
        for q, z in product(range(8), range(2)):
            pair = [events(free, f"{z}{q}"), events(odd, f"{z}{q}f")]
            a, b, out, _, back = pair[0]
            alt, cy, _, inc, other = pair[1]
            assert b[:152] == cy[:152] and back == other
            assert out[0] == pair[1][2][0] == 3 + site + z
            assert b[3 * z] == 3 and a[: out[0]] == alt[: out[0]]
            replies = receipts = matches = 0
            for i, k in enumerate(b[:152]):
                receipts += k >= 3
                if k != back:
                    continue
                replies += 1
                if not 19 <= receipts <= 66:
                    continue
                assert b[i - 1] == 3
                launch = out[receipts - 1]
                finish = inc[replies - 1]
                change = Counter(alt[:finish])
                change.subtract(a[:launch])
                if (q + z) % 2 == site:
                    assert [change[j] for j in range(6)] == [0, 0, 0, 1, -1, -1]
                    if q == site and not z and i + 1 == (42 if not site else 38):
                        assert (launch, finish) == (
                            (123, 122) if not site else (112, 111)
                        )
                    counts["negative"] += 1
                else:
                    assert all(change[j] == int(j in (1 + site, 3)) for j in range(6))
                    counts["positive"] += 1
                matches += 1
            assert matches == 16
            projection(pair)
    assert counts == {"positive": 256, "negative": 256}
    return counts["negative"], counts["positive"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
