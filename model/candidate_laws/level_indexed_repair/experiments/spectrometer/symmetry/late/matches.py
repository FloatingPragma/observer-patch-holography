"""Equal orientations on balanced words from a common preparation."""

from copy import deepcopy
from fractions import Fraction
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "matches.json.gz"
frame = run_path(str(HERE / "frames.py"))
books, cap = frame["reader"], frame["CAP"]
target = run_path(str(HERE / "questions.py"))
SETTINGS = [(0, 109031), (1, 109032)]
RULES = list(product(range(5), repeat=2))
WORDS = ["".join(w) for w in product("AB", repeat=12) if w.count("A") == 6]
BLOCK = cap["BLOCK"]


def power(word):
    return sum({"AB": 1, "BA": -1, "AA": 0, "BB": 0}[word[j:j+2]]
               for j in range(0, len(word), 2))


def forecast(word):
    return (1 + target["rotations"](power(word))) / 2


def turns(a, sites, sections):
    """Apply each of the 25 rules to each book with the same initial frame."""
    mul = frame["MUL"]
    pair = []
    for u in (0, a.bea):
        slot = sites.index(u)
        events = [e for row in sections for e in frame["local"](a, u, row[slot])]
        positions = []
        for i, o in RULES:
            steps = [frame["POW"][p][k] for k in (o, i) for p in range(12)]
            x = 0
            for event in events:
                x = mul[steps[event]][x]
            positions.append(x)
        pair.append(positions)
    return list(zip(*pair, strict=True))


def issue(base, word, grant, reserve):
    bank = reserve(base, cap["donors"](base.a, word))
    rows = []
    grant(bank, word, rows)
    return bank, rows


def search(base, grant, reserve, blocks):
    """Keep the extremes per joint reading. Break ties in lexical order."""
    a = base.a
    sites = list(np.flatnonzero(a.active))
    bins = [{} for _ in RULES]
    digest = sha256()
    for word in WORDS:
        end, rows = issue(base, word + BLOCK*blocks, grant, reserve)
        digest.update(bytes.fromhex(end.fingerprint()))
        p = forecast(word)
        for group, key in zip(bins, turns(a, sites, rows), strict=True):
            low, high = group.get(key, ((p, word), (p, word)))
            group[key] = (min(low, (p, word)), high if high[0] >= p else (p, word))
    pairs = [min((p-q, w, v) for (p, w), (q, v) in group.values()) for group in bins]
    return [[w, v] for _, w, v in pairs], digest.hexdigest()


def witnesses(a, opened, arms, pairs, blocks):
    """Recover every answer from the retained contact books alone."""
    positions, common = {}, None
    assert len(pairs) == len(RULES)
    assert set(arms) == {w for pair in pairs for w in pair}
    for word, sections in arms.items():
        assert word in WORDS and 1 <= blocks <= cap["LIMIT"]
        ledger = deepcopy(opened)
        for x, row in zip(word, sections[:len(word)], strict=True):
            ledger.read(row, x)
        mark = ledger.credit[0], ledger.credit[ledger.bea]
        start = len(ledger.direct)
        for x, row in zip(BLOCK*blocks, sections[len(word):], strict=True):
            ledger.read(row, x)
        assert ledger.caught_up(mark) and books["trips"](ledger.direct[start:]) >= 2
        summary = (ledger.hand, ledger.credit, ledger.sent, ledger.labels, ledger.pages,
                   ledger.known, ledger.peer)
        if common is None:
            common = summary
        assert common == summary
        positions[word] = turns(a, ledger.workers, sections)
    gaps = []
    for n, (w, v) in enumerate(pairs):
        assert positions[w][n] == positions[v][n]
        gaps.append(forecast(v) - forecast(w))
    return gaps


def record(setting):
    _, _, reserve, _ = cap["library"]()
    level, seed = setting
    trial = level, seed, False
    cold, base, warm, grant = cap["enrol"](trial, False)
    a = cold.a
    opened = books["opening"](a, warm)
    cap["verify"](opened, base)
    # Choose the common length on the lexicographically first word.
    first, _ = issue(base, WORDS[0], grant, reserve)
    mark = first.credit[[0, a.bea]]
    start = cap["positions"](first)[0]
    later = reserve(first, cap["donors"](a, BLOCK*cap["LIMIT"]))
    for blocks in range(1, cap["LIMIT"]+1):
        grant(later, BLOCK, None)
        if np.all(later.known[a.active] >= mark) and cap["direct"](later, start, 2):
            break
    else:
        raise AssertionError("No common block length")
    pairs, digest = search(base, grant, reserve, blocks)
    other, replica, control, flip = cap["enrol"](trial, True)
    assert warm == control and other.fingerprint() == cold.fingerprint()
    assert base.fingerprint() == replica.fingerprint()
    arms, reference = {}, {}
    for word in sorted({w for pair in pairs for w in pair}):
        message, early = issue(base, word, grant, reserve)
        end, late = issue(message, BLOCK*blocks, grant, reserve)
        cut = cap["positions"](message)[0]
        assert cap["direct"](end, cut, 2)
        assert np.all(end.known[a.active] >= message.credit[[0, a.bea]])
        ledger = cap["extend"](opened, message, word, early)
        cap["extend"](ledger, end, BLOCK*blocks, late)
        flipped, rows = issue(replica, word + BLOCK*blocks, flip, reserve)
        assert early + late == rows and flipped.fingerprint() == end.fingerprint()
        for field in ("stock", "hand", "credit", "debit", "sent", "page", "mask",
                      "known", "first", "direct", "offer", "ack"):
            value = getattr(end, field)
            assert np.array_equal(reference.setdefault(field, value), value)
        assert reference.setdefault("lane", end.progress[0] % 2) == end.progress[0] % 2
        arms[word] = rows
    return [setting, warm, blocks, pairs, arms, digest]


def register(letters):
    """A supplied seven-position memory, updated by local first contacts."""
    x = 0
    for letter in letters:
        if letter is None:
            return None
        x = (int(letter == "B") - x) % 7
    return x


def local_letters(a, workers, rows):
    """The experimenter supplies boundaries, never the letters within them."""
    ada, bea = [], []
    for row in rows:
        first = bytes.fromhex(row[workers.index(0)])[0] & 7
        assert 3 <= first < 6
        payer = a.priority[0, first - 3]
        assert payer in a.near[0, :2]
        ada.append("AB"[int(payer == a.bea)])
        peer = bytes.fromhex(row[workers.index(a.bea)])
        bea.append(("B" if (peer[0] & 7) < 3 else "A") if peer else None)
    return ada, bea


def codebook():
    """Both query forecasts conditional on the retained symbol."""
    result = {}
    for w in WORDS:
        memory = register(w + BLOCK)
        predictions = (forecast(w), forecast(w + "BABA"))
        assert memory == power(w) % 7
        prior = result.setdefault(memory, predictions)
        assert prior == predictions
    return result


def compare_readers(raw):
    for (level, seed), _, blocks, _, arms, _ in json.loads(raw):
        a = books["prepare"](level, seed=seed)
        workers = [u for u in range(a.sink) if a.active[u]]
        absent = 0
        complete = 0
        for word, sections in arms.items():
            ada, bea = local_letters(a, workers, sections)
            assert "".join(ada) == word + BLOCK * blocks
            assert all(y in (None, x) for x, y in zip(ada, bea, strict=True))
            assert register(ada) == power(word) % 7
            absent += bea.count(None)
            if None not in bea:
                assert register(ada) == register(bea)
                complete += 1
        yield level, len(arms), complete, absent


def report(raw):
    for expected, result in zip(SETTINGS, json.loads(raw), strict=True):
        setting, warm, blocks, pairs, arms, digest = result
        assert tuple(setting) == expected and len(bytes.fromhex(digest)) == 32
        a = books["prepare"](setting[0], seed=setting[1])
        opened = books["opening"](a, warm)
        gaps = witnesses(a, opened, arms, pairs, blocks)
        yield expected, (len(warm)-1)//4, blocks, len(arms), gaps


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    if "--read" not in sys.argv:
        rows = [record(s) for s in SETTINGS]
        raw = json.dumps(rows, separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), len(raw), ARCHIVE.stat().st_size)
    print(codebook(), list(compare_readers(raw)))
    for label, warm, blocks, count, gaps in report(raw):
        print(label, warm, blocks, count, min(gaps), max(gaps),
              sum(g >= Fraction(3, 5) for g in gaps))
