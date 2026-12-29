"""After 64 free grants, measure both candidate apices from seven gates on the same bank."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[1]
RANGE = FREE.parent
sys.path.insert(0, str(FREE))
from source_records import load, source_archive  # noqa: E402

sys.path.insert(0, str(RANGE.parent))
from acquire_beams import (  # noqa: E402
    GATES,
    INSIDE,
    PERIOD,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    prepare,
    reserve,
    settle,
    since,
)

sys.path.insert(0, str(RANGE / "six_receivers"))
from acquire_modes import move, SWITCHES  # noqa: E402


def expose(parent, order):
    stock = {h: 3 * PERIOD + len(order) + 1 for h in GATES}
    bank = reserve(parent, stock)
    pieces = {}
    for h in order:
        start = checkpoint(bank)
        markers = {g: 1 for g in GATES}
        markers[h] += 3 * PERIOD
        advance_reserved(bank, markers, limit=0)
        move(bank, {h: 3 * PERIOD}, ring=INSIDE)
        assert all(bank.stock[u] == 1 for u in INSIDE)
        pieces[str(h)] = dict(
            versions=[int(start[v]) for v in GATES],
            words=since(bank, start),
        )
    advance_reserved(bank, {h: 1 for h in GATES}, limit=0)
    assert not bank.remaining
    bank.advance()
    assert bank.settled
    return dict(order=order, columns=pieces)


def run():
    original = load(FREE / "held-books.json.gz")
    seeds = source_archive(1503)
    cold = Settlement(prepare(202, seed=1503, stock=4, reverse_priority=True)).advance()
    surveys = {}
    for m in range(16):
        source = settle(cold, grants(m, SWITCHES, "location"))
        assert (
            since(source, checkpoint(cold))
            == seeds["modes"]["location"]["runs"][str(m)]["words"]
        )
        bank = reserve(source, {47: 64})
        for native in original[f"1503/{m}"]["flights"]:
            cut = checkpoint(bank)
            advance_reserved(bank, [47])
            assert since(bank, cut) == native
        assert bank.settled and not bank.remaining
        surveys[str(m)] = expose(bank, GATES)
        if m in (0, 11):
            surveys[f"{m}/reverse"] = expose(bank, tuple(reversed(GATES)))
    return surveys


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "gate-books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(
        "The held free-flight prefixes, seven-terminal exposures and reversed orders replayed."
    )
