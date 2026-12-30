"""Two local counters with their own funding, between two first reports."""

from hashlib import sha256
import json
import lzma
from pathlib import Path

HERE = Path(__file__).resolve().parent
FILE = HERE / "pilots.json.xz"
CLOCK = {0: 5, 10: 23}
STARTS = (3, 21, 19)
SEEDS = (31000, 31001)
ARMS = ("both", "no16", "no1", "solo", "low")


def sequence(site):
    address, near, priority, tape = site
    assert len(set(near)) == 3 and sorted(near) == sorted(priority)
    for t in bytes.fromhex(tape):
        k, mask = t % 8, t >> 3
        assert k < 6
        yield k < 3, near[k] if k < 3 else priority[k - 3], mask


def count(site, pilot):
    """Use one receiver book. Neither the start nor the source book enters."""
    entries = [(p, mark) for sent, p, mark in sequence(site) if not sent]
    first = []
    for bit in (1, 16):
        j = next((i for i, (_, mark) in enumerate(entries) if mark & bit), None)
        if j is None or entries[j][0] != 3:
            return None
        first.append(j)
    start, stop = first
    if start >= stop:
        return None
    clock = sum(p == pilot for p, _ in entries[start + 1:stop])
    ordinal_gap = sum(p == 3 for p, _ in entries[start:stop])
    return clock, ordinal_gap, stop - start


def match(books):
    sites = {int(h): list(sequence(site)) for h, site in books.items()}
    for h, entries in sites.items():
        for v in books[str(h)][1]:
            if v in sites:
                assert [m for sent, p, m in entries if sent and p == v] == [
                    m for sent, p, m in sites[v] if not sent and p == h]
    return sites


def load():
    raw = lzma.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "07336a249a7c072f80530a7f5bbabd55a68080e513b98ac6ee0b36c5bdaa5419"
    return json.loads(raw)


def replies(sites, n):
    """Check that the writer answers the nth paid visit with its first copy to 3."""
    writer = sites[8]
    issues = [p for sent, p, _ in writer if sent]
    assert issues[:n] == [19, 21, 3][-n:]
    first = next(i for i, (sent, p, _) in enumerate(writer) if sent and p == 3)
    assert sum(not sent and p == 3 for sent, p, _ in writer[:first]) == n
    relay = sites[3]
    aware = next(i for i, (sent, _, m) in enumerate(relay) if not sent and m & 16)
    assert relay[aware][1] == 8
    for v in CLOCK:
        assert sum(sent and p == v for sent, p, _ in relay[:aware]) == n


def check():
    data = load()
    assert set(data) == {f"{s}/{v}/{arm}" for s in SEEDS for v in STARTS for arm in ARMS}
    for seed in SEEDS:
        for n, start in enumerate(STARTS, 1):
            trials = {arm: data[f"{seed}/{start}/{arm}"][0] for arm in ARMS}
            sites = {arm: match(books) for arm, books in trials.items()}
            for arm in ("both", "low"):
                replies(sites[arm], n)
            paid = []
            for h, pilot in CLOCK.items():
                readings = {arm: count(books[str(h)], pilot) for arm, books in trials.items()}
                paid.append(readings["both"])
                assert readings["low"][:2] == (n if h == 0 else 0, n)
                active = trials["both"][str(h)][3]
                for arm, bit in (("no1", 1), ("no16", 16)):
                    assert readings[arm] is None
                    muted = trials[arm][str(h)][3]
                    on, off = bytes.fromhex(active), bytes.fromhex(muted)
                    j = next(i for i, t in enumerate(on) if t % 8 >= 3 and t >> 3 & bit)
                    assert on[:j] == off[:j] and on[j] ^ off[j] == bit * 8
                for arm in ("both", "solo"):
                    visits = [p for sent, p, _ in sites[arm][pilot] if sent][:12]
                    assert len(visits) == 12 and len(set(visits)) == 3 and visits == visits[:3] * 4
            # The forecast uses the counter at 0 only.
            assert paid[1][0] == paid[0][0]
            assert all(row[:2] == (n, n) for row in paid)
            credits = ((2, 2), (5, 5), (7, 7)) if seed == 31000 else ((2, 2), (4, 4), (6, 7))
            assert tuple(row[2] for row in paid) == credits[n - 1]
            print(seed, start, paid)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
