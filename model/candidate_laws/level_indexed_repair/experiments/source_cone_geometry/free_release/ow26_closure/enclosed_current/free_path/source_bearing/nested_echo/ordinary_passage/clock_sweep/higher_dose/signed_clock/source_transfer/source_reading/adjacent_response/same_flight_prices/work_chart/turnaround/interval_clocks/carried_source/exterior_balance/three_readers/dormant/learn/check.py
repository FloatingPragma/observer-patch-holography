"""Which earlier relay action can 31 distinguish at credit 108?"""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parents[1] / "survey/read.py"))
S, SOURCE, load = (R[k] for k in ("S", "SOURCE", "load"))
TARGET = {14: 162, 31: 108, 46: 93}
ARMS = (0, 268, 270)
BUYERS = (16, 29, 33, 35, 48, 54, 75)
OLD = "8c30cccaf1f3f82de395e3aef88f821cfdf109006f16bf9722665800a8f1fe7f"
DIGEST = "21b24d296c1ed69c08a3b351687522a1996b0ee0aa37ce9d87194c3df48e1b41"


def archive(name, digest):
    raw = decompress((HERE / name).read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def unmark(flight):
    return dict(flight, books=R["plain"](flight))


def audit():
    data = archive("marks.json.gz", DIGEST)
    old = archive("books.json.gz", OLD)
    _, _, roster, sink, _ = SOURCE["F"]["F"]["PRIOR"]["input_opening"]()
    SOURCE["R"]["register"](roster, data["roster"])
    past = load(HERE.parents[1] / "past.json.gz")["at25/original"]
    initial = S["opening"](past, roster, sink)
    results = {}
    for payer in ARMS:
        cases = data["trials"][str(payer)]
        base = R["duplicate"](initial)
        before = {int(u): w[2] for u, w in past.items()}
        if payer:
            payee = payer - 49
            S["deliver"](base, payee, base[payer])
            assert cases["past"]["books"] == {
                str(payer): "01" if payer == 270 else "02",
                str(payee): "05",
            }
            for k, w in cases["past"]["books"].items():
                before[int(k)] += w
        else:
            assert not cases["past"]["books"]
        for buyer in BUYERS:
            row = cases["cases"][str(buyer)]
            earlier = old["trials"][str(payer)]["cases"][str(buyer)]
            assert unmark(row["probe"]) == earlier["probe"]
            assert set(row["trains"]) == {"0", "7", "25", "33", "52"}
            for caller in (7, 52, 0, 25, 33):
                marks = R["duplicate"](base)
                words = before.copy()
                tags = Counter({270: 1, 268: 2})
                found = {}
                labels = {}
                histories = {}

                chain = row["trains"][str(caller)]
                if caller in (7, 52):
                    assert list(map(unmark, chain)) == earlier["trains"][str(caller)]
                assert len(chain) <= 12
                for i, flight in enumerate((row["probe"], *chain)):
                    u = caller if i else buyer
                    path, _ = SOURCE["ROUTE"](u, R["plain"](flight), roster, sink)
                    if i == 0:
                        where = [t for t, v in enumerate(path) if v == 31]
                        assert len(where) >= 3 and not set(path[: where[2] + 2]) & {
                            219,
                            221,
                            268,
                            270,
                        }
                    issued = Counter()
                    rows = []
                    for v, w in zip(path, path[1:]):
                        ix = issued[v]
                        op = bytes.fromhex(flight["books"][str(v)])[ix]
                        assert op % 8 < 3 and op // 8 == tags[v]
                        issued[v] += 1
                        if w == sink:
                            break
                        receipt = bytes.fromhex(flight["books"][str(w)])[issued[w]]
                        assert receipt % 8 >= 3 and receipt // 8 == tags[v]
                        issued[w] += 1
                        tags[w] |= tags[v]
                        S["deliver"](marks, w, marks[v])
                        k = marks[w][w]
                        rows.append([w, k, marks[w][0], marks[w][25]])
                        if w in TARGET and (
                            k == TARGET[w] or (w == 31 and 105 <= k <= 107)
                        ):
                            found[w, k] = marks[w].copy()
                            labels[w, k] = receipt // 8
                            histories[w, k] = (
                                words.get(w, "")
                                + flight["books"][str(w)][: 2 * issued[w]]
                            )
                    assert rows == flight["arrivals"]
                    assert flight["purchase"] == [u, len(words.get(u, "")) // 2, 1]
                    for k, w in flight["books"].items():
                        words[int(k)] = words.get(int(k), "") + w
                assert all((u, k) in found for u, k in TARGET.items())
                results[buyer, caller, payer] = (found, labels, histories)
    return results


def check():
    res = audit()
    misses = Counter()
    counts = Counter()
    for (buyer, caller, payer), (found, labels, histories) in res.items():
        for t in (105, 106, 107):
            ref, _, history = res[buyer, caller, 0]
            assert histories[31, t] == history[31, t] and found[31, t] == ref[31, t]
        for u, k in TARGET.items():
            r = found[u, k]
            assert labels[u, k] == {0: 3, 268: 1, 270: 2}[payer]
            counts[caller] += 1
            if caller in (7, 52):
                if payer == 270 and not (r[0] > 159 and r[25] == 118):
                    assert (r[0], r[25]) == (159, 118)
                    misses[buyer, caller] += 1
                if payer != 270:
                    assert (r[0], r[25]) == (159, 118 if payer == 0 else 116)
        assert all(found[31, 108][k] == found[46, 93][k] for k in (0, 25))
        if caller == 25 and payer == 270:
            assert tuple(found[31, 108][k] for k in (0, 25)) == (159, 119)
            assert tuple(found[14, 162][k] for k in (0, 25)) == (161, 122)
    assert misses == {(b, 52): 3 for b in (29, 48, 75)}
    assert counts == {c: 63 for c in (7, 52, 0, 25, 33)}
    print(
        "First 126 reports:",
        126 - misses.total(),
        "correct. Relay labels passed",
        sum(counts.values()),
        "including 189 reserved.",
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
