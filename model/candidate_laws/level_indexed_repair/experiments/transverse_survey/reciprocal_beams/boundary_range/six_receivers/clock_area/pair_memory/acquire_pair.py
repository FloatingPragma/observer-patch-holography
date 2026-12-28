"""Acquire successive four-grant clearings and compare retained donor readings."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
BEAMS = HERE.parents[3]
sys.path.insert(0, str(BEAMS))
from acquire_beams import (  # noqa: E402
    AMP,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    pay,
    prepare,
    reserve,
    settle,
    since,
)

sys.path.insert(0, str(AMP / "parity_report"))
from acquire_reports import A, B, transfers_at, tree  # noqa: E402

sys.path.insert(0, str(BEAMS / "boundary_range" / "free_return"))
from source_records import source_archive  # noqa: E402

DONORS = (4, 6, 0, 2)
PAIRS = ((0, 3), (2, 9), (4, 13), (6, 1))
ROOTS = ((A, 15, 30), (B, 30, 15))
HOMES = A | B


def prepare_first(cold, historic, mask):
    bank = settle(cold, grants(mask, PAIRS, "location"))
    assert (
        since(bank, checkpoint(cold))
        == historic["modes"]["location"]["runs"][str(mask)]["words"]
    )
    return bank


def segment(source, grants_to_add):
    start = checkpoint(source)
    bank = settle(source, grants_to_add)
    return bank, since(bank, start)


def marker(bank, home, quantity):
    matches = [
        v
        for (h, v), amounts in bank.funding_log.items()
        if h == home and quantity in amounts
    ]
    assert len(matches) == 1
    return matches[0]


def local_change(bank, home, first_end, latest_start, latest_end, mode):
    def net(lo, hi):
        tape = bank.words(home)[lo:hi] & 7
        return len(tape) - 2 * int((tape >= 3).sum())

    first = net(0, first_end) - 3  # original stock four, final stock one
    latest = (
        net(latest_start, latest_end) - 2
    )  # funded separator, equilibrium at each end
    assert first in (0, 1) and latest in (0, 1)
    return latest if mode == "forget" else (first ^ latest)


def report(source, mode, first_cuts=None, latest_cuts=None):
    budget = {h: 14 + 2 * (h in (15, 30)) for h in HOMES}
    bank = reserve(source, budget)
    start = checkpoint(bank)
    advance_reserved(bank, {h: 13 for h in HOMES}, limit=0)
    for region, root, _ in ROOTS:
        children, order = tree(bank.near, region, root)
        for h in order:
            advance_reserved(bank, [h], limit=0)
            change = 0
            if h in DONORS:
                first = marker(bank, h, 2) if first_cuts is None else first_cuts[h]
                last = first if latest_cuts is None else latest_cuts[h]
                change = local_change(bank, h, first, last, start[h], mode)
            for child in children[h]:
                _, received = transfers_at(bank, h, child, start[h])
                assert 1 <= received <= 3
                change += received - 1
            assert 0 <= change <= 2
            pay(bank, array("i", [h]) * (3 * (1 + change)))
    for root in (15, 30):
        advance_reserved(bank, [root], limit=0)
    shared = checkpoint(bank)
    exchange = since(bank, start)
    witness = []
    for _, h, peer in ROOTS:
        issued, received = transfers_at(bank, h, peer, start[h])
        agree = (issued + received) % 2 == 0
        witness.append(agree)
    assert witness[0] == witness[1]
    for (_, h, _), agree in zip(ROOTS, witness, strict=True):
        pay(bank, array("i", [h]) * (3 * (1 + int(agree))))
    for root in (15, 30):
        advance_reserved(bank, [root], limit=0)
    cuts = {str(h): [] for h in HOMES}
    for key, amounts in sorted(bank.funding_log.items()):
        home, version = key
        prior = source.funding_log.get(key, ())
        if len(prior) < len(amounts):
            assert prior == amounts[: len(prior)] and version >= start[home]
            cuts[str(home)].append([version, list(amounts[len(prior) :])])
    return (
        bank,
        dict(exchange=exchange, reply=since(bank, shared), fundingCuts=cuts),
        witness[0],
    )


def fresh_cases(seed):
    historic = source_archive(seed)
    cold = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    result = {}
    for m in range(16):
        first = prepare_first(cold, historic, m)
        mark, bridge = segment(first, {h: 2 for h in DONORS})
        branch = {}
        for n in range(16):
            second, words = segment(mark, grants(n, PAIRS, "location"))
            _, tape, _ = report(second, "truth")
            arm = dict(second=words, comparison=tape)
            if m in (0, 1):
                _, ctrl, _ = report(second, "forget")
                arm["forget"] = ctrl
            branch[str(n)] = arm
        result[str(m)] = dict(separator=bridge, pairs=branch)
    return result


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--stream", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    if args.stream:
        sys.path.insert(0, str(HERE))
        from stream import runs

        result = runs()
        target = HERE / "stream-books.json.gz"
    else:
        result = fresh_cases(1501)
        target = HERE / "books.json.gz"
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(target.read_bytes())
    print("Native source clearings and funded comparisons verified.")


if __name__ == "__main__":
    main()
