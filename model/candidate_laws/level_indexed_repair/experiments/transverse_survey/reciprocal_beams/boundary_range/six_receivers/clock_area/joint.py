"""Read 47's three source windows and the complete terminal survey without resetting."""

from argparse import ArgumentParser
from array import array
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SIX = HERE.parent
FREE = SIX.parent / "free_return"
sys.path.insert(0, str(SIX))
from acquire_modes import (  # noqa: E402
    GATES,
    RING,
    SWITCHES,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    move,
    pay,
    prepare,
    reserve,
    settle,
    since,
)  # noqa: E402

sys.path.insert(0, str(FREE))
from source_records import load, source_archive  # noqa: E402


def windows(bank):
    marks = sorted(
        v for (h, v), amounts in bank.funding_log.items() if h == 47 and 1 in amounts
    )
    assert len(marks) == 64
    local = bank.words(47)
    return [int(((local[marks[n - 1] : marks[n]] & 7) >= 3).sum()) for n in (7, 14, 43)]


def purchase(parent, mode):
    a, b, c = windows(parent)
    x = 2 - a // 3 - int(c % 3 == 0)
    y = 2 - int(b == 0) - int(c >= 3)
    early = (x - y) % 2 == 0
    if mode == "reverse":
        early = not early
    if mode == "blind":
        early = True
    bank = reserve(parent, {47: 3, 13: 3})
    assert bank.stock[26] == 1
    begin = checkpoint(bank)
    advance_reserved(bank, {47: 3, 13: 3}, limit=0)

    def issue(h, n):
        pay(bank, array("i", [h]) * n)

    if early:
        issue(47, 3)
    affordable = bank.stock[26] > 1
    if affordable:
        issue(26, 1)
    issue(13, 3)
    if not early:
        issue(47, 3)
    if not affordable:
        issue(26, 1)
    return since(bank, begin)


def survey(parent, sequence):
    budget = Counter({h: len(sequence) + 1 for h in GATES})
    for h in sequence:
        budget[h] += 40 if h in RING else 120
    bank = reserve(parent, budget)
    portions = []
    cuts = []
    for h in sequence:
        before = checkpoint(bank)
        cuts.append([int(before[g]) for g in GATES])
        marks = Counter({g: 1 for g in GATES})
        n = 40 if h in RING else 120
        marks[h] += n
        advance_reserved(bank, marks, limit=0)
        move(bank, {h: n})
        portions.append(since(bank, before))
    cuts.append([int(checkpoint(bank)[g]) for g in GATES])
    advance_reserved(bank, {g: 1 for g in GATES}, limit=0)
    assert not bank.remaining and all(bank.stock[h] == 1 for h in RING)
    for i, marks in enumerate(cuts):
        for g, version in zip(GATES, marks, strict=True):
            want = 121 if i < len(sequence) and sequence[i] == g else 1
            assert want in bank.funding_log[g, version]
    return dict(
        callers=sequence,
        words=portions,
        gateMarks=cuts,
        countsAt47=windows(bank),
        tasks={m: purchase(bank, m) for m in ("true", "blind", "reverse")},
    )


def run():
    historic = source_archive(1503)
    free = load(FREE / "held-books.json.gz")
    cold = Settlement(prepare(202, seed=1503, stock=4, reverse_priority=True)).advance()
    out = {}
    for m in range(16):
        src = settle(cold, grants(m, SWITCHES, "location"))
        assert (
            since(src, checkpoint(cold))
            == historic["modes"]["location"]["runs"][str(m)]["words"]
        )
        bank = reserve(src, {47: 64})
        for i in range(64):
            before = checkpoint(bank)
            advance_reserved(bank, [47])
            assert since(bank, before) == free[f"1503/{m}"]["flights"][i]
        seq = (47, 13, *GATES)
        out[f"{m}/forward"] = survey(bank, seq)
        if m in (0, 3):
            out[f"{m}/reverse"] = survey(bank, seq[::-1])
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("18 continuous source, geometry and local paid-response surveys verified.")
