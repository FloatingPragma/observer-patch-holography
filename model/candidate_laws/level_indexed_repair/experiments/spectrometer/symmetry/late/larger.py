"""Two recipients and the other ends of their contacts on a fresh Level 2."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
cap = run_path(str(HERE / "capture.py"))
ARCHIVE = HERE / "larger.json.gz"
SEED = 109021


def panel(a):
    keep = {0, a.bea}
    return sorted(keep.union(int(v) for u in keep for v in a.near[u] if v != a.sink))


def record(reverse):
    prepare, settlement, reserve, advance = cap["library"]()
    a = prepare(2, seed=SEED)
    cold = settlement(a).advance(reverse=reverse)
    assert cold.settled and a.sink not in a.near[0]
    sites = panel(a)

    def cut(b, start):
        return [b.words(u)[start[u]:].tobytes().hex() for u in sites]

    def admit(parent, word):
        bank = reserve(parent, cap["donors"](a, word))
        rows = []
        for letter in word:
            start = cap["positions"](bank)
            advance(bank, cap["donors"](a, letter), reverse=reverse)
            assert bank.settled
            rows.append(cut(bank, start))
        return bank, rows

    base, warm = admit(cold, cap["BLOCK"])
    words, digests = {}, [cold.fingerprint(), base.fingerprint()]
    for word in cap["WORDS"]:
        end, rows = admit(base, word + cap["BLOCK"])
        words[word] = rows
        digests.append(end.fingerprint())
    return [sites, [cut(cold, dict.fromkeys(sites, 0)), *warm], words, digests]


def links(a, sites, rows):
    """Match every direction at either reader including packet masks and order."""
    assert sites == panel(a)
    links = set()
    for u in (0, a.bea):
        for v in a.near[u]:
            v = int(v)
            if v != a.sink:
                links.update(((u, v), (v, u)))
    for row in rows:
        books = dict(zip(sites, map(bytes.fromhex, row), strict=True))
        for u, v in links:
            outgoing = list(a.near[u]).index(v)
            incoming = 3 + list(a.priority[v]).index(u)
            assert bytes(x >> 3 for x in books[u] if x & 7 == outgoing) == bytes(
                x >> 3 for x in books[v] if x & 7 == incoming)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    result = record(False)
    assert result == record(True)
    raw = json.dumps(result, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with ARCHIVE.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    print(sha256(raw).hexdigest(), len(raw), ARCHIVE.stat().st_size)
