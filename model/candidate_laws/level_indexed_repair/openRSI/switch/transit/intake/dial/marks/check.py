"""Replay all passive reports reaching observer 233 and check the eight registrations."""

from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE.parents[1] / "readings.py"))
R = READ["R"]
DIRECT = (2, 20, 52, 110, 186, 280)
PAIRS = [(u, 233) for u in DIRECT] + [(186, 37), (280, 37)]


def books(reference, prior, opening, reverse, key):
    """Restore even the entries that carried a mark before the purchase."""
    words, row = READ["panel"](prior, reference, reverse, key)
    assert len(words) == 241 and len(opening) == 162
    roster = {int(u): v for u, v in row["roster"].items()}
    if reverse:
        roster[27] = [roster[27][0], roster[27][1][::-1]]
    assert set(map(int, opening)) <= words.keys()
    full = {}
    for v, after in words.items():
        start = bytes.fromhex(opening.get(str(v), ""))
        assert all(entry < 6 for entry in start)
        before = READ["S"]["answer"](v, start, roster)
        n, j = row["start"][str(v)][:2]
        assert len(before) == n + j and sum(inc for inc, _ in before) == n
        full[v] = before + after
    return full, R["H"]["graph"](full, row["sink"])


def relay(full, records, omit=False):
    """The two payers of 233 register 37 separately. Match each issue by ordinal."""
    mail = defaultdict(deque)
    for sender in (186, 280):
        trace = records[f"{sender}-37"][str(sender)]
        n = 0
        for inc, target in full[sender]:
            if inc:
                n += 1
            elif target == 233:
                assert n > 0
                mail[sender].append(trace[n - 1])
        assert n == len(trace)
    assert len(mail[186]) == 5 and list(mail[280]) == [26]
    marks = []
    latest = 0
    for inc, payer in full[233]:
        if inc:
            offered = mail[payer].popleft()
            if not (omit and payer == 280):
                latest = max(latest, offered)
            marks.append(latest)
    assert not any(mail.values()) and len(marks) == 6
    return marks


def census(full, pred, records, key):
    """Check every receipt of each registered reader, in both directions."""
    assert len(pred) == (17221 if key == "A" else 17201)
    assert set(records) == {f"{u}-{v}" for u, v in PAIRS}
    sources = defaultdict(set)
    for u, v in PAIRS:
        sources[u].add(v)
        sources[v].add(u)
    # An incoming payment copies the payer's knowledge. Count the remote
    # receipts in the union of the local and matched payment pasts.
    counts = Counter()
    ready = deque(t for t in pred if not pred[t])
    later = defaultdict(list)
    for t, earlier in pred.items():
        for p in earlier:
            later[p].append(t)
    traces = defaultdict(list)
    done = {}
    for source in sources:
        done[source] = {}
    visited = 0
    while ready:
        t = ready.popleft()
        visited += 1
        v, i = t
        inc = full[v][i][0]
        for source, values in done.items():
            latest = max((values[p] for p in pred[t]), default=0)
            if inc and source == v:
                latest += 1
            values[t] = latest
            if inc and source in sources[v]:
                traces[v, source].append(latest)
        for child in later[t]:
            counts[child] += 1
            if counts[child] == len(pred[child]):
                ready.append(child)
    assert visited == len(pred)
    for u, v in PAIRS:
        assert records[f"{u}-{v}"] == {str(u): traces[u, v], str(v): traces[v, u]}
    # A second calculation follows every ancestral entry from 233's own receipts.
    past = [
        Counter(v for v, j in R["reached"](pred, (233, i)) if full[v][j][0])
        for i, (inc, _) in enumerate(full[233])
        if inc
    ]
    assert len(past) == 6
    marks = {u: [row[u] for row in past] for u in full}
    for u in DIRECT:
        assert marks[u] == records[f"{u}-233"]["233"]
    assert marks[37] == relay(full, records)
    assert relay(full, records, True)[2:5] == [24, 24, 27]
    assert marks[37] == [16, 16 if key == "A" else 18, 24, 26, 27, 28]
    assert marks[110] == [15, 16, 24, 25, 27, 31]
    assert marks[186] == [3, 6, 9, 10, 12, 15]
    assert marks[2] == ([20, 20] if key == "A" else [19, 22]) + [28, 28, 29, 34]
    assert marks[20] == [18, 20 if key == "A" else 23, 29, 30, 32, 32]
    assert marks[52] == ([42, 46, 63] if key == "A" else [42, 47, 64]) + [64, 67, 72]
    assert marks[280] == [0, 0, 0, 3, 3, 3]
    return marks


def fractions(marks, key):
    both = {}
    for u, values in marks.items():
        if u == 233:
            continue
        a, b, c = values[2:5]
        assert a <= b <= c
        if a < b < c:
            both[u] = F(b - a, c - a)
    expected = {u: F(1, 3) for u in (9, 20, 35, 39, 108, 110, 186)}
    expected.update({37: F(2, 3), 79: F(1, 4)})
    if key == "A":
        expected[52] = F(1, 4)
    assert both == expected
    for goal, error in [(F(5, 7), F(1, 21)), (F(8, 13), F(2, 39))]:
        assert min(abs(f - goal) for f in both.values()) == error > F(1, 25)
    # A declared weight on 280 fits either middle fraction. Test both
    # rules on the other two intervals of the same five-stop book.
    for weight, target in [(F(1, 2), F(5, 7)), (F(1, 5), F(8, 13))]:
        dates = [a + weight * b for a, b in zip(marks[233], marks[280], strict=True)]
        _, t2, t3, t4, t5, t6 = dates
        assert (t4 - t3) / (t5 - t3) == target
        assert (t6 - t5) / (t3 - t2) == 1
    print(
        key, len(both), "of 240 remote marks advance on both gaps. 37 alone gives 2/3."
    )


def main():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "b58efe652eb17cc26bb86dfa70ba63d88122272a84db4086db84bdef3cfd852e"
    )
    data = json.loads(raw)
    prior = READ["archive"](
        "marks", "d73dbb50af4aaab50411071d5dc321ef5cb6943ebb35a9089dc849e9f781186b"
    )
    panels = list(R["H"]["panels"]())
    assert len(panels) == 8 and data.keys() == prior.keys() == {"0", "1"}
    for mode, tests in data.items():
        for k, key in enumerate("AB"):
            full, pred = books(
                panels[2 + k], prior[mode][key], tests["opening"][key], mode == "1", key
            )
            records = {
                name: rows[key] for name, rows in tests.items() if name != "opening"
            }
            fractions(census(full, pred, records, key), key)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
