"""Read the four clocks from the paid books. No service state or time."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PORTS = {1: (2, 10), 7: (2, 8), 13: (2, 22), 3: (6, 12)}


def read(contacts, local, paid, reverse=False):
    """Match the first ticket on each incoming side before the closing debit."""
    sources = sorted(set(contacts) - set(PORTS))
    sent = {}
    for h, row in zip(sources, paid, strict=True):
        sent[h] = {}
        for w in bytes.fromhex(row):
            assert w % 8 < 3
            to = contacts[h][w % 8]
            assert to not in sent[h]
            sent[h][to] = w >> 3
    for h, text in zip(PORTS, local, strict=True):
        *words, close = bytes.fromhex(text)
        assert close % 8 < 3
        slots = sorted(contacts[h], reverse=reverse)
        assert [w % 8 for w in words] == [3 + j for j, s in enumerate(slots) if h in sent[s]]
        payers = set()
        for word in words:
            s = slots[word % 8 - 3]
            assert sent[s][h] == word >> 3
            payers.add(s)
        x, y = PORTS[h]
        yield int(x in payers), int(y in payers), close % 8


def answers(records, question):
    if question not in ("single", "either", "matched"):
        raise ValueError(question)
    for x, y, door in records:
        if door == 2:
            continue
        if question == "single" and x != y:
            yield x, door
        if question == "either":
            yield x | y, door
        if question == "matched" and x == y:
            yield x, door


def counters(signs):
    """Count ticks per pair. Compare resets, ternary memory and distinct visits."""
    free = wrapped = fresh = 0
    position = residue = path = 0
    visited = set()
    for i in range(0, len(signs) - 1, 2):
        (x, a), (y, b) = signs[i:i+2]
        position += a - b
        residue = (residue + a - b) % 3
        if x != y or position == 0:
            free += 1
            position = 0
        if x != y or residue == 0:
            wrapped += 1
            residue = 0
        if path not in visited:
            fresh += 1
            visited.add(path)
        if x != y:
            path = 0
            visited.clear()
        else:
            path += a - b
    return free, wrapped, fresh


def audit():
    raw = gzip.decompress((HERE / "windows.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "b51703e919d3024d9e9e97dce1014d993859738d91767cc2ae6adcfeeff1ad8f"
    data = json.loads(raw)
    contacts = {int(k): v for k, v in data["contacts"].items()}
    assert data["runs"] == "5331ef516cf593490cc2f9116750c4b9bc4b23252b0777a8ce124311c842a6a7"
    assert len(data["series"]) == 3 * 16384
    expected = product((0, 1), PORTS, (2, 3, 4), product(range(3), repeat=3))
    grid, coupled = Counter(), {}
    for test, row in zip(expected, data["grid"], strict=True):
        reverse, h, dose, setting, local, paid = row
        assert test == (reverse, h, dose, tuple(setting))
        words = dict(zip(PORTS, read(contacts, local, paid, bool(reverse)), strict=True))
        assert sum(words[j][0] for j in (1, 7, 13)) == dose - 1
        if h != 3 and dose != 4:
            i, j, k = setting
            if dose == 2:
                coupled[reverse, h, (i+1) % 3, j, k] = words
            else:
                old = coupled[reverse, h, i, j, k]
                assert old[3] == words[3]
                for station in (1, 7, 13):
                    x, y, z = old[station]
                    assert words[station] == (1-x, y, z)
        grid[(reverse, h, dose, *words[h])] += 1
    for reverse, h, dose, x, y, z in product((0, 1), PORTS, (2, 3, 4), range(2), range(2), range(3)):
        u = dose - 1 if h != 3 else 1
        assert grid[reverse, h, dose, x, y, z] == (u if x else 3-u) * (1 if y else 2)

    streams = {(h, dose): [] for h in PORTS for dose in (2, 3, 4)}
    for index, (local, paid) in enumerate(data["series"]):
        dose = index % 3 + 2
        words = dict(zip(PORTS, read(contacts, local, paid), strict=True))
        assert sum(words[h][0] for h in (1, 7, 13)) == dose - 1
        for h, answer in words.items():
            streams[h, dose].append(answer)
    assert streams[3, 2] == streams[3, 3] == streams[3, 4]
    report = {}
    for key, records in streams.items():
        for question in ("single", "either", "matched"):
            signs = list(answers(records, question))
            report[(*key, question)] = (len(signs), sum(s for s, _ in signs), *counters(signs))
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for label, totals in audit().items():
        print(*label, *totals)
