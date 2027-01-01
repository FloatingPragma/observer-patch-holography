"""Detect the order of two alternating operations from matched return periods."""

from collections import Counter, deque
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "check.py"))
B = R["B"]
C, E, P, IDS = (B[k] for k in ("C", "E", "P", "IDS"))
OUT = HERE / "offset.json.gz"
PLAN = (8, 8, 21)
PATTERN = (3, 10, 8, 21, 10, 3, 38, 3, 8, 8, 8, 8, 3, 8, 3, 38, 23, 3, 10, 38, 3, 23)
ORDERS = (PATTERN * 5)[:99]
PULSES = tuple(
    tuple(v for v in IDS if v != u) if j % 2 else (u,) for j, u in enumerate(ORDERS)
)
WORDS = {(0, 1, 3, 2, 0), (0, 2, 3, 1, 0)}


def generate():
    a = run_path(str(HERE / "acquire.py"))
    data = []
    for pr in (False, True):
        expected, grants = P["simulate"](PLAN, PULSES, pr)
        args = a["A"]["apparatus"](pr), PLAN, PULSES, grants
        native = a["A"]["native"]
        b, log = native(*args, False)
        assert (b, log) == native(*args, True)
        assert b == expected and log == P["triggers"](b, pr, PULSES)
        assert len(log) == sum(map(len, PULSES))
        data.append([pr, log, [v.hex() for v in b]])
    return json.dumps(data, separators=(",", ":")).encode()


def transitions(table):
    # The first entry for each label uses a single grant. The second
    # assumes a grant to all but one. Do not identify the chosen workers.
    return {
        (k, b): frozenset(
            C["label"](k, tuple(v for v in IDS if v != i) if b else (i,)) for i in IDS
        )
        for k in table
        for b in (0, 1)
    }


def possible(table, edges, key, limit=None):
    """Explore both possible starting orders with the same observations."""
    alphabet = {key(x) for x in table.values()}
    fibres = {
        x: frozenset(k for k, y in table.items() if key(y) == x) for x in alphabet
    }
    q = deque((s, s, 0, (x,)) for x, s in fibres.items())
    seen = set()
    decided = {}
    while q:
        left, right, b, w = q.popleft()
        if not (left and right):
            decided[w] = int(bool(right))
            continue
        # At bounded depth enumerate all words, including identical final sets.
        if limit:
            if len(w) == limit:
                continue
        else:
            state = left, right, b
            if state in seen:
                continue
            seen.add(state)
        a = frozenset(v for k in left for v in edges[k, b])
        c = frozenset(v for k in right for v in edges[k, 1 - b])
        for x, s in fibres.items():
            if (a | c) & s:
                q.append((a & s, c & s, 1 - b, w + (x,)))
    return decided, len(seen)


def first_decision(table, edges, sequence):
    states = [set(table), set(table)]
    for j, x in enumerate(sequence):
        for b in (0, 1):
            if j:
                states[b] = {v for k in states[b] for v in edges[k, (j - 1 + b) % 2]}
            states[b] = {k for k in states[b] if table[k] == x}
        assert any(states)
        if not all(states):
            return j + 1, int(bool(states[1]))
    return None


def paths(table, word, first):
    # Count latent explanations, keeping equal shifts from distinct choices separate.
    counts = {k: 1 for k in table if table[k] == int(word[0])}
    for j, label in enumerate(word[1:]):
        dest = Counter()
        for k, n in counts.items():
            for i in IDS:
                shift = tuple(v for v in IDS if v != i) if (j + first) % 2 else (i,)
                z = C["label"](k, shift)
                if table[z] == int(label):
                    dest[z] += n
        counts = dest
    return sum(counts.values())


def audit():
    table = R["U"]["prove"]()
    edges = transitions(table)
    pairs, _ = possible(table, edges, lambda x: x, limit=5)
    assert pairs == dict.fromkeys(WORDS, 1)
    for key, size in ((R["z"], 4), (lambda x: x % 2, 28), (lambda x: x // 2, 28)):
        decided, n = possible(table, edges, key)
        assert not decided and n == size
    for head in ("0132", "0231"):
        for end, total in (("", (9, 17)), ("0", (0, 8)), ("3", (31, 31))):
            assert tuple(paths(table, head + end, b) for b in (0, 1)) == total
    k = C["label"]((2, 6), PLAN)
    expected = [table[k]]
    for j, pulse in enumerate(PULSES, 1):
        k = C["label"](k, pulse)
        if not j % 22:
            assert k == C["label"]((2, 6), PLAN)
        expected.append(table[k])
    raw = decompress(OUT.read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "093e09e3d8e3006a5a70a7c18157c26771d81c2bf95180b4858e017858d6b3e1"
    )
    data = json.loads(raw)
    assert [pr for pr, _, _ in data] == [False, True]
    for pr, log, records in data:
        b = tuple(map(bytes.fromhex, records))
        assert P["triggers"](b, pr, PULSES) == log
        w = B["readings"](b)
        assert w == tuple(expected)
        for start in range(0, 88, 22):
            for j, code in ((0, "01323"), (5, "01320"), (11, "02310"), (16, "02313")):
                excerpt = w[start + j : start + j + 5]
                assert excerpt == tuple(map(int, code))
                assert tuple(map(R["z"], excerpt)) == (0, 1, 0, 1, 0)
                assert first_decision(table, edges, excerpt) == (
                    (5, 1) if j % 2 else None
                )
        print("Priority", pr, "first cycle", "".join(map(str, w[:22])))
    old = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(old).hexdigest() == R["SHA"]
    lengths = {False: [], True: []}
    for pr, _, _, records in json.loads(old):
        seq = B["readings"](tuple(map(bytes.fromhex, records)))[26:]
        d = first_decision(table, edges, seq)
        if d:
            assert d[1] == 0
            lengths[pr].append(d[0])
    assert all(sorted(a) == [16, 23, 24, 35, 38, 39, 54, 68] for a in lengths.values())
    print("Earlier sweep", sorted(lengths[False]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if "--record" in sys.argv or "--native" in sys.argv:
        raw = generate()
        print(sha256(raw).hexdigest())
        if "--record" in sys.argv:
            with OUT.open("xb") as file:
                file.write(compress(raw, compresslevel=5, mtime=0))
        assert decompress(OUT.read_bytes()) == raw
    if "--record" not in sys.argv:
        audit()
