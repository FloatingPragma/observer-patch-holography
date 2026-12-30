"""Acquire unsegmented local books. No command cuts enter the two-reader decoder."""

from dataclasses import replace
import gzip
from itertools import combinations
import json
import lzma
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from order_acquire import Settlement, advance_reserved, prepare, prepare_prefix, records, reserve


def survey(level, rev, old):
    start, prefix = prepare_prefix(level, rev)
    assert all(value == old[k] for k, value in prefix.items())
    readers = (0, start.a.bea)
    cuts = start.credit + start.debit
    panel = {}
    for chosen in combinations(range(14), 7):
        trial = reserve(start, {u: 21 for u in readers})
        for i in range(14):
            donor = readers[int(i not in chosen)]
            for _ in range(3):
                advance_reserved(trial, [donor])
                assert trial.settled
        assert not trial.remaining
        code = "".join("A" if i in chosen else "B" for i in range(14))
        panel[code] = [trial.words(u)[cuts[u]:].tobytes().hex() for u in readers]
    print(level, rev, len(panel), "complete programmes", flush=True)
    return panel


def control(rev):
    mesh = prepare(0, stock=1, reverse_priority=rev)
    hand = mesh.hand.copy()
    for path in ((0, 5, 16, 27, 36), (0, 3, 6, 21, 32),
                 (11, 14, 29, 34), (11, 18, 31, 28, 35)):
        for u, v in zip(path, path[1:] + (mesh.sink,)):
            if (u, v) not in ((0, 3), (11, 18)):
                hand[u] = mesh.near[u].tolist().index(v)
    start = Settlement(replace(mesh, hand=hand)).advance()
    cases = {}
    for length in (1, 2, 3):
        for order in ("AB", "BA"):
            bank = reserve(start, {0: length, 11: length})
            for c in order:
                for _ in range(length):
                    advance_reserved(bank, [0 if c == "A" else 11])
                    assert bank.settled
            saved = records(bank, start.credit, start.credit)
            saved["funding"] = sorted([u, i, list(b)] for (u, i), b in bank.funding_log.items())
            cases[f"{length}/{order}"] = saved
    return cases


def run(record):
    old = json.loads(gzip.decompress((HERE / "order.json.gz").read_bytes()))
    data = {k: survey(int(k[0]), bool(int(k[2])), block) for k, block in old.items()}
    for rev in (0, 1):
        data[f"control/{rev}"] = control(bool(rev))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "three.json.xz"
    if record:
        with path.open("xb") as f:
            f.write(lzma.compress(raw))
    assert lzma.decompress(path.read_bytes()) == raw
    print("Both readers' complete message books and the shorter controls match.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    run(bool(sys.argv[1:]))
