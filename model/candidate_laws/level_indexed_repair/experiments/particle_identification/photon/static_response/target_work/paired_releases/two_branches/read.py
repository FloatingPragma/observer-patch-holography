"""Decode both ends of the branch tests without the native simulator."""

from collections import Counter
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def main():
    assert __debug__
    old = load(HERE.parent / "books.json.gz")
    new = load(HERE / "books.json.gz")
    sites, chart = old["sites"], old["chart"]
    pairs = list(combinations_with_replacement(range(6), 2))

    def edge(u, action):
        payer, status, frame = action
        assert u == payer
        if status == 8:
            assert not frame
            return None
        assert status == 0
        only = bytes.fromhex(frame[str(u)])
        assert len(only) == 1 and only[0] < 3
        v = chart[str(u)][0][only[0]]
        assert set(frame) == {str(u), str(v)}
        assert frame[str(v)] == bytes([3 + chart[str(v)][1].index(u)]).hex()
        return v

    counts = Counter()
    for panel in old["pairs"]:
        for i in range(6):
            frame = panel[pairs.index((i, i))]
            u, near, far = sites[i], sites[6 + i], sites[12 + 2 * i]
            if str(12 + 2 * i) not in frame:
                continue
            word = bytes.fromhex(frame[str(i)])
            assert word[0] < 3 and word[1] < 3
            a, b = (chart[str(u)][0][z] for z in word[:2])
            assert a == near and b in sites[:6] and b != u
            # N receives twice, then issues once to F. Paying either named
            # input would leave the identical two local books and final stock.
            once = 3 + chart[str(near)][1].index(u)
            assert bytes.fromhex(frame[str(6 + i)]) == bytes(
                [once, once, chart[str(near)][0].index(far)]
            )
            counts[u] += 1
    assert list(counts[s] for s in sites[:6]) == [41] * 6

    s, n, f = sites[0], sites[6], sites[12]
    b = chart[str(s)][0][(chart[str(s)][0].index(n) + 1) % 3]
    expected = {
        "blank": ([], [None, None], None, (False, False)),
        "single": ([s], [n, None], None, (True, False)),
        "preloadedSingle": ([s], [n, None], f, (True, False)),
        "delayed": ([s], [n, None], None, (True, False)),
        "together": ([s, s], [n, b], None, (True, True)),
        "nearOnly": ([n], [None, None], None, (True, False)),
        "ringOnly": ([b], [None, None], None, (False, True)),
        "substitute": ([n, b], [None, None], None, (True, True)),
    }
    assert set(new) == {"365", "438"}
    for opening, arms in new.items():
        assert set(arms) == set(expected)
        for label, (funding, source, capacity, topology) in expected.items():
            data = arms[label]
            assert data["grants"] == funding
            assert data["later"] == ([s] if label == "delayed" else [])
            assert [edge(s, a) for a in data["source"]] == source
            assert edge(n, data["capacity"]) == capacity
            probes = data["probes"]
            assert probes["nearFirst"] == probes["ringFirst"][::-1]
            nv, bv = [
                edge(u, a) for u, a in zip((n, b), probes["nearFirst"], strict=True)
            ]
            assert (nv is not None, bv is not None) == topology
            if nv is not None:
                assert nv == (sites[13] if label == "preloadedSingle" else f)
            if bv is not None:
                assert bv == (s if opening == "438" else sites[4])
                assert bv not in {n, b, f}

        def physical(frame):
            return {str(sites[int(i)]): w for i, w in frame.items()}

        orig = old["pairs"][int(opening)][0]
        assert (
            arms["delayed"]["science"] == arms["together"]["science"] == physical(orig)
        )
        assert (str(f) in arms["together"]["science"]) == (opening == "438")
        assert arms["single"]["science"] == physical(old["singles"][int(opening)][0])
        assert (
            str(f) in arms["preloadedSingle"]["science"]
            and str(f) not in arms["single"]["science"]
        )
        assert arms["together"]["probes"] == arms["substitute"]["probes"]
        assert arms["blank"]["science"] == {}
    print(
        "246/246 positive source tags began with separate near and ring payments; "
        "the near catcher later received twice and issued once."
    )
    print(
        "Both openings: two reports in both test orders, one per single-branch standard; "
        "the early capacity test detected the preloaded single."
    )
    print(
        "Delayed and joint admission shared all terminal science books. "
        "The unfunded second source opportunity distinguished the admissions."
    )


if __name__ == "__main__":
    main()
