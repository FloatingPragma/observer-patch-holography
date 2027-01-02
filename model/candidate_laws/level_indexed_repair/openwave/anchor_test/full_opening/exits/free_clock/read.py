"""Compare every repeated contact and separate timing from local turns."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

ROOT = Path(__file__).resolve().parents[1]
X = run_path(str(ROOT / "read.py"))
D = X["DOORS"]
SITES = range(38)
EXITS = [v for v in SITES if 38 in D[v]]
ARCS = {(v, w) for v in SITES for w in D[v] if w != 38}
N = len(ARCS)
assert N == 108 and all((w, v) in ARCS for v, w in ARCS)


def intervals(path):
    # Step i ends with the receipt at path[i]. No terminal payment is timed.
    links = list(zip(path, path[1:-1]))
    where = {}
    answers = {}
    for i, link in enumerate(links, 1):
        if link in where:
            assert link not in answers
            j = where[link]
            terms = [tuple(path[k - 1 : k + 2]) for k in range(j, i)]
            answers[link] = terms
        where[link] = i
    first = answers.pop((26, 25))
    assert len(first) == 104 and len(answers) == 10
    common = answers[25, 8]
    assert len(common) == 108 and all(
        Counter(t) == Counter(common) for t in answers.values()
    )
    direct = (26, 25, 8)
    detour = (26, 25, 32, 21, 32, 25, 8)
    delta = Counter(common)
    delta.subtract(first)
    assert +delta == Counter(detour[i : i + 3] for i in range(5))
    assert -delta == Counter([direct])
    # Nonseparable dependence makes every duration equal. A separable
    # positive handling-and-flight model pays strictly more for the detour.
    assert all(
        sum(5 if t == direct else 1 for t in span) == 108
        for span in [first, *answers.values()]
    )


def check():
    raw = decompress((ROOT / "two.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e"
    )
    seen, laps, markers = Counter(), {}, {}
    for seed, opening, pairs, records in json.loads(raw):
        if not pairs:
            continue
        slots, hand, lane = X["initial"](seed, 0, opening)
        data = {tuple(key): (prefix, z) for key, prefix, (z,) in records}
        for a, b in pairs:
            for label, key in zip(
                ("none", "A", "B", "AB", "AA", "BB"),
                ((), (a,), (b,), (a, b), (a, a), (b, b)),
                strict=True,
            ):
                seen[label] += 1
                prefix, page = data[key]
                ready = X["trace"](hand, slots, lane, [(v,) for v in key], prefix)
                _, words, paths = X["RUN"](D, slots, ready, [26])
                assert page == words[0][1]
                path = paths[0]
                links = list(zip(path, path[1:]))
                starts = [
                    i for i in range(len(links) - N) if set(links[i : i + N]) == ARCS
                ]
                assert not starts or starts[-1] - starts[0] < N
                if label == "AB":
                    for w in (13, 16):
                        markers[seed, w] = (
                            sum(x % 8 >= 3 for x in bytes.fromhex(opening[str(w)])),
                            page.get(str(w)),
                        )
                if not starts:
                    continue
                assert label == "AB"
                i, j = starts[0], starts[-1]
                assert starts == list(range(i, j + 1))
                assert links[i:j] == links[i + N : j + N]
                assert path[j] in EXITS and path[j + N :] == [path[j], 38]
                laps[seed] = (a, b, i, j, path[j], len(links))
                if seed == 1744:
                    intervals(path)
                    assert links[0] == links[104] == (26, 25)
                    assert set(links[:104]) == ARCS - {
                        (25, 32),
                        (32, 21),
                        (21, 32),
                        (32, 25),
                    }
                    assert links[1:11] == links[109:119]
                    assert links[11] == (33, 20)
    assert set(seen.values()) == {114}
    assert laps == {519: (33, 34, 5, 19, 35, 128), 1744: (34, 37, 1, 11, 33, 120)}
    for w, other in ((13, 1953), (16, 2218)):
        assert markers[1744, w] == markers[other, w]
        assert markers[1744, w][0] == 93
    print(seen, laps)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
