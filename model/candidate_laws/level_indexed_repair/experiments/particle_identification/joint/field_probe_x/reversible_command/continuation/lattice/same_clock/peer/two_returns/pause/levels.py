"""Read the longer experiment and verify the finite clock dimension witnesses."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "read.py"))


def transition(first, second, buyer, middle, leaf, state, feed):
    """Saturated input prediction, used only to forecast the observed bits."""
    excess, waiting, a, b = state
    back = [second[(b+i) % 3] for i in range(min(waiting, 3))]
    excess += feed + back.count(middle)
    out = [first[(a+i) % 3] for i in range(min(excess, 3))]
    updated = (excess - len(out), waiting - len(back) + out.count(leaf),
               (a + len(out)) % 3, (b + len(back)) % 3)
    return updated, int(buyer in out)


def patterns(sites, chart):
    p, h, d, s, x, f, y = sites

    def trace(middle, leaf, feed, state, steps):
        words = []
        first, second = chart[middle][0], chart[leaf][0]
        assert set(second) == {middle, -1}
        assert set(first) == {p, leaf, d if feed == 2 else -1}
        for _ in range(steps):
            state, bit = transition(first, second, p, middle, leaf, state, feed)
            words.append(bit)
        return state, words

    zero = (0, 0, 0, 0)
    end, slow = trace(s, x, 1, zero, 8)
    assert end == zero and sum(slow) == 3
    before, _ = trace(f, y, 2, zero, 2)
    assert before == (0, 1, 1 if p == 662994 else 2, 1)
    end, fast = trace(f, y, 2, before, 4)
    assert end == before and sum(fast) == 3
    end, _ = trace(f, y, 2, (2, *before[1:]), 3)
    assert end == before
    return slow, fast


def forecasts(words, slow, fast):
    # The free fast cycle begins at contact three. The slow one starts at one.
    def pair(t, k):
        return slow[(t-1) % 8], fast[(t-3+k) % 4]

    for k, word in enumerate(words):
        assert word == tuple(pair(t, k) for t in range(57, 193))
    # A ninth delay of one ninth advances the slow branch too.
    return sum(words[9][j][0] != words[0][j+1][0] for j in range(48))


def pairs(run, chart, sites):
    """P reads through its 192nd complete intake with a receipt from H."""
    p, h, _, s, _, f, _ = sites
    word = bytes.fromhex(run["words"][str(p)])
    groups = word.split(bytes((0, 1, 2)))
    assert not groups[0] and len(groups) >= 194
    a, b, tick = [3 + chart[p][1].index(u) for u in (s, f, h)]
    for g in groups[1:193]:
        assert set(g) <= {a, b, tick} and len(g) == len(set(g)) and tick in g
    return tuple((int(a in g), int(b in g)) for g in groups[57:193])


def witnesses(words):
    """Check all lags at which eight consecutive questions fit."""
    for k, left in enumerate(words):
        for r, right in enumerate(words):
            for j in range(len(left) - 7):
                assert (left[j:j+8] != right[:8]) == bool(j % 8 or (k-r) % 4)


def lag_price(m, limit):
    """Minimum support for the witnessed zero overlaps alone. See LEVELS.md."""
    assert m >= 4 and limit >= 7
    size, contact, grant = min((8*m, m, 1), (4*(limit+1), 1, limit+1))
    for j in range(limit+1):
        for k in range(1-m, m):
            if j % 8 or k % 4:
                assert (j*contact+k*grant) % size
    return size


def dimension(words):
    m = len(words)
    n = (m+3)//4
    assert 8*n-1 <= min(map(len, words)) - 8
    witnesses(words)
    # Position j*m+k on the finite Fourier clock. Equal positions
    # must predict equal answers, even beyond one period.
    table = {}
    for k, word in enumerate(words):
        for j, value in enumerate(word):
            assert table.setdefault((j*m+k) % (8*m), value) == value
    assert len(table) == 8*m
    assert len(table) == lag_price(m, len(words[0])-8)
    return len(table)


def series():
    more = LAB["archive"](
        HERE / "sixteen.json.gz",
        "2ea35daa3ac54b23ccd3be648afc5ed896d68da3c0b888cac89f03c1783b0722",
    )
    for base, first, last, extra in zip(*LAB["archives"](), more, strict=True):
        sites = base["sites"]
        chart = {}
        for panel in (base, first, last, extra):
            assert sites == panel["sites"]
            for key, value in panel["chart"].items():
                assert chart.setdefault(int(key), value) == value
        records = [base["runs"]["free"]]
        records.extend(first["runs"][str(k)] for k in range(1, 8))
        records.append(last["runs"]["8"])
        assert set(map(int, extra["runs"])) == set(range(9, 17))
        records.extend(extra["runs"][str(k)] for k in range(9, 17))
        yield sites, chart, records


def check():
    out = {}
    for sites, chart, records in series():
        words = []
        for k, run in enumerate(records):
            grants = {2+3*i: sites[5] for i in range(k)}
            LAB["replay"](chart, sites, run, grants)
            words.append(pairs(run, chart, sites))
        missed = forecasts(words, *patterns(sites, chart))
        early = [w[:48] for w in words]
        assert dimension(early[:8]) == 64 and dimension(early[:9]) == 72
        assert dimension(early) == 136
        witnesses(words)
        # Lags needed for 0 <= s <= 8 and r <= 16.
        assert 16*8 <= len(words[0]) - 8
        out[sites[0]] = missed
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
