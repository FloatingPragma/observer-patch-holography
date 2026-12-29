"""Execute the full service to settlement. Save words and separate scoring cuts."""

from dataclasses import replace
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "opening_chart.py"))


def capture(template, design, reverse, setup=lab["setup"], wide=False):
    from engine import Settlement, VERSION

    assert VERSION == "level_indexed_repair/0.1"
    level, rotation, descending, mode, setting = design
    disc, _, _ = lab["chart"](level, rotation, wide)
    a, index = template(level, reverse)
    sides, excess = setup(level, rotation, mode, setting, wide)
    stock = a.stock.copy()
    hand = a.hand.copy()
    priority = a.priority.copy()
    if descending:
        priority.sort(axis=1)
        priority = priority[:, ::-1].copy()
    keep, stop = lab["span"](level)
    if wide:
        keep += 1
        stop = 8 if level == 5 else 16
    assert keep + stop <= disc.radius
    panel = []
    for h in sorted(sides):
        u = 2 * index[h] + disc.distance[h] % 2
        assert stock[u] == 1 and not a.mask[u]
        if wide and disc.distance[h] < disc.radius:
            assert [a.names[v // 2] for v in a.near[u]] == list(lab["discs"]["near"](h))
        stock[u] += excess[h]
        hand[u] = sides[h]
        if disc.distance[h] <= keep:
            panel.append(u)
    bank = Settlement(replace(a, hand=hand, stock=stock, priority=priority))
    checkpoints = []
    for _ in range(stop):
        bank.advance(limit=1, reverse=reverse)
        assert not bank.settled
        checkpoints.append([len(bank.words(u)) for u in panel])
    words = [bank.words(u).tobytes() for u in panel]
    bank.advance(reverse=reverse)
    assert bank.settled
    records = []
    for u, word, lengths in zip(panel, words, zip(*checkpoints), strict=True):
        assert bank.words(u).tobytes().startswith(word)
        marks = "".join(str(b - a) for a, b in zip((0, *lengths), lengths))
        assert len(marks) == stop and set(marks) <= set("0123")
        records.append([word.hex(), marks])
    return records, bank.fingerprint(), bank


def terminal(blank, bank):
    """Infer signed advance from the two openings. Check the entire terminal panel."""
    import numpy as np

    stock = blank.a.stock.copy()
    delta = (bank.a.hand - blank.a.hand + 1) % 3 - 1
    change = np.zeros_like(bank.sent)
    for u in np.flatnonzero(delta):
        sign = delta[u]
        k = blank.a.hand[u] if sign > 0 else bank.a.hand[u]
        v = blank.near[u, k]
        assert v != bank.a.sink
        stock[u] -= sign
        stock[v] += sign
        change[u, k] = sign
    assert np.array_equal(bank.a.stock, stock)
    assert np.array_equal(bank.sent + change, blank.sent)
    assert np.array_equal(bank.hand, blank.hand)
    assert np.array_equal(bank.stock, blank.stock)
    assert not np.array_equal(bank.tape, blank.tape)


def replay():
    ordinary = {}
    template = run_path(str(lab["legacy"] / "mirror_run.py"))["template"]
    for i, design in enumerate(lab["trials"]()):
        first, inner, first_bank = capture(template, design, False)
        second, outer, second_bank = capture(template, design, True)
        for reverse, bank in enumerate((first_bank, second_bank)):
            if design[-1] == "blank":
                ordinary[reverse] = bank
            elif not design[-1].startswith(("side", "stock")):
                terminal(ordinary[reverse], bank)
        assert first == second
        if design[0] == 5:
            assert inner == outer
        yield [design, inner, outer, first]
        if (i + 1) % 42 == 0:
            print(i + 1, flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    raw = json.dumps(list(replay()), separators=(",", ":")).encode()
    file = lab["FILE"]
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(sha256(raw).hexdigest())
