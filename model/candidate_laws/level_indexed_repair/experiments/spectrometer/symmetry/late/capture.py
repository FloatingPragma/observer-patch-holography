"""Run the two late questions on settled level-indexed repair v0.1 banks."""

from hashlib import sha256
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "questions.json.gz"
BLOCK = "AABB"
WORDS = ("BABABA", "BABBAA", "ABAABB", "ABABAB")
ASK = (BLOCK, "BABA")
LIMIT = 128
TRIALS = tuple(product((0, 1), (109011, 109012), (False, True)))


def library():
    sys.path.insert(0, str(HERE.parents[3]))
    try:
        from continuation import advance_reserved, reserve
        from engine import Settlement, VERSION, prepare
    finally:
        sys.path.pop(0)
    assert VERSION == "level_indexed_repair/0.1"
    return prepare, Settlement, reserve, advance_reserved


def donors(a, text):
    return [int(a.near[0, ord(x) - ord("A")]) for x in text for _ in range(3)]


def positions(bank):
    return bank.debit + bank.credit


def take(bank, start):
    """The actual new words, separated by the laboratory's grant boundaries."""
    return [bank.words(u)[start[u]:].tobytes().hex() for u in np.flatnonzero(bank.a.active)]


def direct(bank, start, trips):
    """Read Ada's own book. Accept a subsequence of alternating direct contacts."""
    slot = 3 + list(bank.a.priority[0]).index(bank.a.bea)
    count = 0
    for word in bank.words(0)[start:]:
        if word & 7 == (1 if count % 2 == 0 else slot):
            count += 1
            if count == 2*trips:
                return True
    return False


def ready(bank):
    a = bank.a
    u, side = np.nonzero(a.active[:, None] & (a.near != a.sink))
    v = a.near[u, side]
    return (np.all(bank.debit[a.active] > 0) and bank.credit[0] >= 200
            and np.array_equal(bank.mask[u], bank.mask[v])
            and np.array_equal(bank.page[u] != 0, bank.page[v] != 0))


def verify(reader, bank):
    """Check the reconstructed packets and both reported clock histories."""
    workers = reader.workers
    for field in ("hand", "credit", "known"):
        assert np.array_equal(getattr(bank, field)[workers],
                              [getattr(reader, field)[u] for u in workers])
    for u in workers:
        assert bank.mask[u] == reader.labels[u] and bank.debit[u] == reader.sent[u]
        for k, bits in enumerate((3, 5, 9, 17, 6, 10, 18, 12, 20, 24)):
            stored = int(bank.page[u, k])
            page = (stored % (1 << 32) - 1, stored >> 32) if stored else None
            assert reader.pages[u].get(bits) == page
    assert list(bank.direct[:2]) == reader.peer
    for i, marks in enumerate(reader.front):
        assert np.array_equal(bank.front[i, :len(marks)], marks)


def extend(reader, bank, text, rows):
    from copy import deepcopy
    copy = deepcopy(reader)
    for x, section in zip(text, rows, strict=True):
        copy.read(section, x)
    verify(copy, bank)
    return copy


def enrol(trial, reverse):
    prepare, settlement, reserve, advance = library()
    level, seed, priority = trial
    a = prepare(level, seed=seed, reverse_priority=priority)
    assert a.near[0, 1] == a.bea and a.sink not in a.near[0]
    cold = settlement(a).advance(reverse=reverse)
    assert cold.settled and np.all(cold.stock[a.active] == 1)
    warm = [take(cold, np.zeros_like(cold.debit))]

    def grant(bank, text, keep):
        for x in text:
            start = positions(bank)
            advance(bank, donors(a, x), reverse=reverse)
            assert bank.settled
            if keep is not None:
                keep.append(take(bank, start))

    # Enrollment uses a separate copy. Reserve no unspent units in the evidence.
    test = reserve(cold, donors(a, BLOCK*LIMIT))
    start = None
    for duration in range(1, LIMIT):
        grant(test, BLOCK, None)
        if start is None:
            if ready(test):
                start = positions(test)[0]
        elif direct(test, start, 1):
            break
    else:
        raise AssertionError("Preparation limit")
    base = reserve(cold, donors(a, BLOCK*(duration+1)))
    grant(base, BLOCK*(duration+1), warm)
    return cold, base, warm, grant


def record(trial, reverse):
    cold, base, warm, grant = enrol(trial, reverse)
    a = cold.a
    _, _, reserve, _ = library()
    if not reverse:
        read = run_path(str(HERE / "read.py"))
        opened = read["opening"](a, warm)
        verify(opened, base)
    test = reserve(base, donors(a, WORDS[0] + BLOCK*LIMIT))
    grant(test, WORDS[0], None)
    threshold = test.credit[[0, a.bea]].copy()
    start = positions(test)[0]
    for wait in range(1, LIMIT+1):
        grant(test, BLOCK, None)
        if np.all(test.known[a.active] >= threshold) and direct(test, start, 2):
            break
    else:
        raise AssertionError("Continuation limit")

    # Physical readings use the saved words. The following internal checks
    # compare the future transition inputs and the independently allocated queue.
    digests = [cold.fingerprint(), base.fingerprint()]
    result, future = {}, {}
    for word in WORDS:
        encoded = reserve(base, donors(a, word))
        record_word = []
        grant(encoded, word, record_word)
        digests.append(encoded.fingerprint())
        later = reserve(encoded, donors(a, BLOCK*wait))
        continuation = []
        grant(later, BLOCK*wait, continuation)
        digests.append(later.fingerprint())
        for field in ("stock", "hand", "credit", "debit", "sent", "page", "mask",
                      "known", "first", "direct", "offer", "ack"):
            value = getattr(later, field)
            assert np.array_equal(future.setdefault(field, value), value)
        assert future.setdefault("lane", int(later.progress[0]) % 2) == later.progress[0] % 2
        if not reverse:
            first = extend(opened, encoded, word, record_word)
            second = extend(first, later, BLOCK*wait, continuation)
        answers = []
        for parent, question in product((encoded, later), ASK):
            end = reserve(parent, donors(a, question))
            records = []
            grant(end, question, records)
            digests.append(end.fingerprint())
            if not reverse:
                extend(first if parent is encoded else second, end, question, records)
            answers.append(records)
        result[word] = [record_word, continuation, answers]
    return [trial, warm, result, digests]


def acquire():
    for trial in TRIALS:
        row = record(trial, False)
        assert row == record(trial, True)
        yield row


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest(), len(raw), ARCHIVE.stat().st_size)
