"""Read the exterior payment patterns without consulting the instrument books."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "memory.py"))
W = M["W"]
ROUTE = (368, 375, 370, 277, 282, 287, 284)
PIN = "80491136c1b4d2e838e977cfa4370c185c5c2bdef55de8b985e7fd0a532d07d3"


def rows():
    raw = (HERE / "outside.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    yield from json.loads(gzip.decompress(raw))


def journal(row, u):
    """Matchable issues and receipts on a funded book. Skip any opening issues."""
    received, issued, incoming = Counter(), Counter(), None
    intakes, out, where = [], [], {}
    for is_input, items in M["C"]["B"]["blocks"](row, u):
        if is_input:
            incoming = {}
            for v, payload in items:
                assert v not in incoming
                ticket = v, u, received[v], payload
                received[v] += 1
                where[ticket] = len(intakes)
                incoming[v] = ticket
            continue
        batch = {}
        for v, payload in items:
            assert v not in batch
            batch[v] = u, v, issued[v], payload
            issued[v] += 1
        assert len(batch) == 3
        out.append(batch)
        if incoming is not None:
            intakes.append(incoming)
        incoming = None
        if len(intakes) == 596:
            break
    assert len(intakes) == 596
    return intakes, out, where


def instruments(row):
    """Select the paired samples. Bit sequences leaving this function have no ticket numbers."""
    at = {u: journal(row, u) for u in (*ROUTE, 522, 527, 539)}
    origins = {}
    for batch in at[522][1]:
        left, right = batch[527], batch[539]
        if left in at[527][2] and right in at[539][2]:
            origins[at[527][2][left]] = at[539][2][right]
    ends = {}
    for i in range(590):
        current = i
        for u, v in zip(ROUTE, ROUTE[1:]):
            inc, out, _ = at[u]
            ticket = out[current+len(out)-len(inc)][v]
            current = at[v][2][ticket]
        ends[i] = current
    assert all(t[i+1] == t[i]+1 for t in (ends, origins) for i in range(589))

    def line(site, payer, times=range(590)):
        return bytes(payer not in at[site][0][i] for i in times)

    local = line(527, 520), line(527, 524)
    relay = line(368, 273), line(284, 275, ends.values())
    target = line(539, 542, (origins[i] for i in range(590)))
    return local, relay, target


def segments(word):
    return [word[i:]+word[:i] for i in range(len(word))]


def template(training, instrument):
    left = {trial[instrument][0][100:244] for trial in training}
    assert len(left) == 1
    right = [trial[instrument][1][100:421] for trial in training]
    tables = {}, {}
    for j, words in enumerate((sorted(left), right)):
        for b, word in enumerate(words):
            for i, bits in enumerate(segments(word)):
                tables[j].setdefault(bits, []).append((b, i))
    return tables


def decode(tables, left, right):
    first = tables[0].get(left, ())
    second = tables[1].get(right, ())
    return {(b+3*(r-l)) % 9 for _, l in first for b, r in second}, second


def column(values):
    return next(iter(values)) if len(values) == 1 else "tie" if values else "absent"


def shortest(table, right):
    """Minimum window length that resolves the contribution to q for all cyclic shifts."""
    def separates(length):
        seen = {}
        for word, labels in table.items():
            for b, i in labels:
                value = (b+3*i) % 9 if right else i % 3
                if seen.setdefault(word[:length], value) != value:
                    return False
        return True

    return next((n for n in range(1, len(next(iter(table)))+1) if separates(n)), None)


def score():
    data = {}
    baseline = {(row["reverse"], row["message"], int(row["second"])): row for row in M["rows"]()}
    for row in rows():
        key = row["reverse"], row["message"], row["code"]
        assert key not in data
        data[key] = instruments(row)
        if key in baseline:
            intakes = journal(baseline[key], 527)[0]
            assert data[key][0] == tuple(bytes(v not in r for r in intakes[:590]) for v in (520, 524))
    assert data.keys() == baseline.keys() | {(p, q, 2) for p in (False, True) for q in range(9)}
    enrolled = [(False, b, 0) for b in range(3)]
    trained = [data[k] for k in enrolled]
    future = [row[2][100:421] for row in trained]
    tables = [template(trained, j) for j in (0, 1)]
    scores = {}
    for key, trial in data.items():
        out = Counter()
        for start in range(101, 207):
            for j, name in enumerate(("local", "relay")):
                a, b = trial[j]
                q, shifts = decode(tables[j], a[start:start+144], b[start:start+321])
                answer = column(q)
                out[name, "correct" if answer == key[1] else
                    "wrong" if isinstance(answer, int) else answer] += 1
                if j == 0:
                    for delay, label in ((0, "prediction"), (1, "control")):
                        for k in range(60):
                            choices = {future[c][(r+k-delay) % 321] for c, r in shifts}
                            index = start+321+k
                            expected = trial[2][index]
                            answer = column(choices)
                            label_score = "correct" if answer == expected else (
                                "wrong" if isinstance(answer, int) else answer)
                            out[label, label_score] += 1
                            if start == 101 or k == 59:
                                out[label, "distinct", expected, label_score] += 1
        scores[key] = out
    return tables, scores


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    tables, scores = score()
    print("Distinct windows", [[len(t) for t in pair] for pair in tables])
    print("Shortest windows", [[shortest(t, i) for i, t in enumerate(pair)] for pair in tables])
    for code in (-1, 0, 1, 2):
        total = sum((v for k, v in scores.items()
                     if (-1 if k in [(False, b, 0) for b in range(3)] else k[2]) == code), Counter())
        print(code, dict(total))
