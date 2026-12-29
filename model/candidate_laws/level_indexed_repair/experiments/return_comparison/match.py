"""Join triple bursts along actual paid tickets, independent of service dates."""

from collections import defaultdict
import gzip
from itertools import groupby
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def scan(row):
    """Join issues to intakes using both local words, also on the outside arms."""
    triples, delivered, counts = {}, {}, {}
    sites = row["sites"]
    assert len(set(sites)) == 12
    for i, raw in enumerate(row["books"]):
        op = [w & 7 for w in bytes.fromhex(raw)]
        assert all(w < 6 for w in op)
        out, inc = row["doors"][i], row["slots"][i]
        assert [x for x in sorted(out) if x in sites] == sorted(x for x in inc if x in sites)
        counts[i] = ({u: op.count(k) for k, u in enumerate(out) if u in sites},
                     {u: op.count(k+3) for k, u in enumerate(inc) if u in sites})
        if i >= 6:
            continue
        assert set(out) == {sites[(i-1)%6], sites[(i+1)%6], sites[i+6]}
        received, spent = defaultdict(int), defaultdict(int)
        intake = []
        sizes = []
        for issuing, block in groupby(op, lambda w: w < 3):
            words = list(block)
            if not issuing:
                intake = []
                for word in words:
                    u = inc[word-3]
                    received[u] += 1
                    intake.append((u, sites[i], received[u]))
                continue
            payments = []
            for word in words:
                v = out[word]
                spent[v] += 1
                payments.append((sites[i], v, spent[v]))
            if len(payments) == len(intake) == 3 and len({u for u, _, _ in intake}) == 3:
                label = (i, len(sizes))
                triples[label] = (sum(received.values()), received[sites[i+6]], payments)
                for t in intake:
                    delivered[t] = label
            sizes.append(len(payments))
        counts[i] += (sizes,)
    for i in range(12):
        for v, n in counts[i][0].items():
            assert counts[sites.index(v)][1][sites[i]] == n
    return triples, delivered, counts


def traverse(row, sign):
    triples, delivered, counts = scan(row)
    index, expected = (-1, [3, 1, 2]) if sign == "forward" else (0, [3, 2, 1])
    best = []
    for start in triples:
        for step in (1, -1):
            trace = [start]
            while True:
                ticket = triples[trace[-1]][2][index]
                nxt = delivered.get(ticket)
                if nxt is None or nxt[0] != (trace[-1][0] + step) % 6:
                    break
                if len(trace) >= 6:
                    last = trace[-6]
                    i, k = last
                    if nxt != (i, k+3) or counts[i][2][k:k+3] != expected:
                        break
                    a, b = triples[last], triples[nxt]
                    if b[0] != a[0]+6 or b[1] != a[1]+2:
                        break
                trace.append(nxt)
            if len(trace) > len(best):
                best = trace
    return len(best), [triples[point][0] for point in best[:6]]


def capture():
    sys.path.insert(0, str(HERE.parents[1]))
    from engine import Settlement, prepare

    panels = []
    for item in json.loads((HERE / "survey.json").read_bytes()):
        for sign, record in zip(("forward", "backward"), item["signs"], strict=True):
            for ring in record["rings"]:
                a = prepare(item["level"], seed=1477)
                if item["mixed"]:
                    a.stock[::2] = 3*a.active[::2]
                    a.stock[1::2] = a.active[1::2]
                pilots = [next(int(v) for v in a.near[u] if v not in ring) for u in ring]
                sites = ring + pilots
                assert all(a.active[u] for u in sites)
                first = Settlement(a).advance()
                other = Settlement(a).advance(reverse=True)
                assert first.settled and first.fingerprint() == other.fingerprint()
                panels.append(dict(
                    level=item["level"], sites=sites, sign=sign,
                    names=[a.address(u) for u in sites],
                    doors=a.near[sites].tolist(), slots=a.priority[sites].tolist(),
                    books=[first.words(u).tobytes().hex() for u in sites],
                ))
    return panels


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    file = HERE / "rings.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(capture()).encode(), mtime=0))
    candidates = json.loads(gzip.decompress(file.read_bytes()))
    if sys.argv[1:] == ["--native"]:
        assert capture() == candidates
    for row in candidates:
        print(row["level"], row["sign"], traverse(row, row["sign"]))
    for row in json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))[::2]:
        print(row["level"], row["phase"], [
            traverse(dict(row, books=row["arms"][arm]), arm)[0]
            for arm in ("forward", "backward")
        ])
