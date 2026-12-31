"""Did one paid setting change the time to the same signed detector?"""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "timing.py"))
LAB, A, W, add = (S[k] for k in ("LAB", "A", "W", "add"))
X, P, Y, T, U, E, V, GUIDE, CLOCK = (LAB[k] for k in ("X", "P", "Y", "T", "U", "E", "V", "GUIDE", "CLOCK"))
JUNCTION = 32670748
DIGEST = "527168dd613e3b688f9886a33bd4275832c46c2e3dd5061d5fc5446985710357"


def check():
    raw = gzip.decompress((HERE / "switch.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    assert set(data) == {"1", "-1"}
    chart, cal, unit, h, delays = S["calibration"]()
    columns, weights = LAB["S"]["standards"]()
    first = LAB["load"]()
    for sense, case in data.items():
        anchor = first["6/"+sense]
        assert case["source"] == anchor["source"] and case["original"] == anchor["original"]
        for key, contacts in case["contacts"].items():
            u = int(key)
            assert chart[u] == [contacts, sorted(contacts, reverse=True)]
        rows = case["trials"]
        assert set(rows) == {"0", "1", "2", "3"}
        default = rows["0"]
        for i, change in enumerate((0, 1, 3, 0)):
            row = rows[str(i)]
            assert row["opening"] == default["opening"] | {str(JUNCTION): [1, i % 3]}
            assert len(row["turns"]) == i
            settings = LAB["decode"](row["setup"])
            assert settings.get(JUNCTION, b"") == bytes(range(i))
            for j, ticket in enumerate(row["turns"]):
                v = chart[JUNCTION][0][j]
                assert ticket[:3] == [JUNCTION, v, j]
                assert settings[v] == bytes([ticket[3]])

            # No receiver records enter the path or its time comparison.
            bare = row["plain"]["books"]
            upstream = {k: v for k, v in bare.items() if int(k) not in (T, U, E)}
            (guide, clock), words = S["prefixes"](upstream, chart)
            assert clock == list(tuple(LAB["R"]["routes"](12))[1])
            assert len(guide)-1 == 10+2*change
            assert guide[-3:] == [P, Y, T]
            live = list(A["local_passages"](chart, words, set(chart), launch=True))
            last, travel = A["trace"](live, (GUIDE[1], X, 1), guide[:-1])
            assert last == (P, Y, 1)
            if not i:
                earlier = travel
            elapsed = add(travel.copy(), earlier, -1)
            assert cal.implies(add(elapsed, unit, -change))
            n = S["infer"](upstream, chart, cal, unit, h)
            assert n == change-1

            for mode in ("plain", "vacant", "tagged"):
                vacant = mode == "vacant"
                shot = row[mode]
                book = shot["books"]
                pages = LAB["decode"](book)
                expected = Counter(zip(clock, clock[1:]))
                expected.update([(GUIDE[1], X), (CLOCK[1], X), (T, U)])
                if not vacant:
                    expected.update(zip(guide, guide[1:]))
                    expected.update([(T, Y), (Y, P), (P, E)])
                    for u in (X, P, Y):
                        assert book[str(u)] == default[mode]["books"][str(u)]
                    verdict = (1, 3, 2, 1)[i]
                    assert LAB["read_t"](pages[T], chart[T][1]) == verdict
                    assert chart[T][1][pages[T][0] % 8-3] == (Y if n < 0 else CLOCK[-2])
                assert LAB["match"](chart, pages) == expected
                LAB["funded"](row["opening"], pages, vacant=vacant, marked=mode == "tagged", trigger=True)
                price = shot["price"]
                assert price[:-1] == ([{}] if vacant else [])
                assert LAB["match"](chart, LAB["decode"](price[-1])) == {(E, V): 1}
                if mode == "tagged":
                    assert LAB["read_u"](pages[U], chart[U][1].index(T)) == verdict
                    assert {u: w.translate(LAB["STRIP"]) for u, w in pages.items()} == LAB["decode"](bare)
                else:
                    panel = list(A["passages"](chart, book, set(chart), launch=True))
                    S["extend"](chart, book, panel, delays)
                if i == 3:
                    assert shot == default[mode]
            isolated = ([32674310], [33360898], [], [32674310])[i]
            LAB["signed"](chart, guide, isolated, row, columns, weights)
    print("Both optical senses: changes to Y in B returns 0, 1, 3, 0. Signed work -3 in all cases.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
