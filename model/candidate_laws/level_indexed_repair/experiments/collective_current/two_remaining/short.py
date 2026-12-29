"""Forecast paid words in a shrinking region, including a one-grant control."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "short.json.gz"
TAILS = HERE / "tails.json.gz"
RADIUS = 8
CASES = [(level, seed) for level in (1, 2, 202) for seed in range(7481, 7492)]


def radii(near):
    distance = {0: 0}
    queue = [0]
    for h in queue:
        if distance[h] < RADIUS:
            for v in near[h]:
                if v >= 0 and v not in distance:
                    distance[v] = distance[h] + 1
                    queue.append(v)
    return distance


def registers(raw):
    cash = 3
    label = 0
    side = None
    for x in bytes.fromhex(raw):
        slot = x & 7
        if slot >= 3:
            label |= x >> 3
            cash += 1
        else:
            assert side is None or slot == side
            side = (slot + 1) % 3
            cash -= 1
            label = x >> 3
            assert cash >= 0
    assert side is not None
    return cash, side, label


def forecast(near, before, extra):
    """Use only the supplied cut and the journals through it."""
    dist = radii(near)
    assert set(dist) == before.keys()
    accounts = {h: registers(raw) for h, raw in before.items()}
    incoming = {h: sorted(x for x in ns if x >= 0) for h, ns in near.items()}
    if extra:
        n, side, label = accounts[0]
        accounts[0] = n + 1, side, label
    words = {h: bytearray() for h in dist}
    for step in range(RADIUS):
        arrivals = {h: {} for h, d in dist.items() if h % 2 != step % 2 and d < RADIUS - step}
        for h, d in dist.items():
            if h % 2 != step % 2 or d > RADIUS - step:
                continue
            cash, side, label = accounts[h]
            count = min(cash, 3)
            for i in range(count):
                slot = (side + i) % 3
                words[h].append(8 * label + slot)
                v = near[h][slot]
                if v in arrivals:
                    arrivals[v][h] = label
            accounts[h] = cash - count, (side + count) % 3, label
        for v, received in arrivals.items():
            cash, side, label = accounts[v]
            for h in sorted(received):
                label |= received[h]
                words[v].append(8 * received[h] + 3 + incoming[v].index(h))
            accounts[v] = cash + len(received), side, label
    return {str(h): w.hex() for h, w in words.items()}


def digest(rows):
    return sha256(json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def trigger(level, seed, reverse):
    from engine import Settlement, prepare

    a = prepare(level, seed=seed)
    bank = Settlement(a)
    n = 0
    while not bank.settled:
        bank.advance(limit=1, reverse=reverse)
        recent = bank.words(0)[n:]
        n += len(recent)
        if len(recent) and int(recent[0]) & 7 >= 3 and len(recent) < 3:
            break
    else:
        return None
    return bank


def acquire(level, seed, reverse):
    from continuation import reserve, advance_reserved

    bank = trigger(level, seed, reverse)
    if bank is None:
        return {"miss": True}, {}
    a = bank.a
    near = {h: [int(v) if v != a.sink else -1 for v in a.near[h]]
            for h in range(a.sink) if a.active[h]}
    dist = radii(near)
    near = {h: near[h] for h in dist}
    before = {h: bank.words(h).tobytes().hex() for h in dist}
    predicted = [forecast(near, before, extra) for extra in (False, True)]
    stamp = digest(predicted)
    paid = reserve(bank, [0])
    advance_reserved(paid, [0], limit=0)
    actual, fingerprints, tails = [], [], []
    for run in (bank, paid):
        words = {}
        for step in range(RADIUS):
            run.advance(limit=1, reverse=reverse)
            for h, d in dist.items():
                if d == RADIUS - step or (step == RADIUS - 1 and h == 0):
                    words[str(h)] = run.words(h)[len(before[h]) // 2:].tobytes().hex()
        actual.append(words)
        run.advance(reverse=reverse)
        assert run.settled
        fingerprints.append(run.fingerprint())
        tails.append({str(h): run.words(h)[len(before[h]) // 2:].tobytes().hex()
                      for h in near[0] if h >= 0})
    assert actual == predicted, (level, seed, next((i, h, observed[h][:50], expected[h][:50])
        for i, (observed, expected) in enumerate(zip(actual, predicted))
        for h in observed if observed[h] != expected[h]))
    return dict(near={str(h): ns for h, ns in near.items()},
                before={str(h): w for h, w in before.items()},
                forecast=stamp, words=actual, fingerprints=fingerprints), tails


def run():
    data, tails = {}, {}
    for level, seed in CASES:
        case = f"{level}/{seed}"
        row, later = acquire(level, seed, False)
        assert acquire(level, seed, True) == (row, later)
        data[case], tails[case] = row, later
    return data, tails


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Run without options for full replay.")
    sys.path.insert(0, str(HERE.parents[2]))
    for file, data in zip((FILE, TAILS), run(), strict=True):
        raw = json.dumps(data, separators=(",", ":")).encode()
        print(len(raw), sha256(raw).hexdigest())
        if sys.argv[1:] and not file.exists():
            with file.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
