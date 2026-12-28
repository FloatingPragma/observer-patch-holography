"""Give both named receivers the same call and let each decide on its own clock."""

from argparse import ArgumentParser
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from calls import (  # noqa: E402
    PAIRS,
    Settlement,
    advance_reserved,
    checkpoint,
    grants,
    intervals,
    prepare,
    reserve,
    settle,
    since,
    source_archive,
)

TARGETS = (13, 51)
CLOCK = {47: 70, 13: 24, 51: 72}
END, RELEASE = 24, 9


def run_arm(source, ask, enabled, template):
    fuel = {v: 3 * (END + 1) for v in CLOCK.values()}
    bank = reserve(source, fuel | {h: 9 for h in CLOCK})
    start = checkpoint(bank)
    advance_reserved(bank, fuel, limit=0)
    cuts = {}
    decisions = set()
    while True:
        advance_reserved(bank, limit=1)
        words = {h: intervals(bank, h, v, start[h]) for h, v in CLOCK.items()}
        if ask and 47 not in cuts and words[47]:
            cuts[47] = int(bank.credit[47] + bank.debit[47])
            advance_reserved(bank, {47: 9}, limit=0)
        for h in enabled:
            if h not in decisions and len(words[h]) == RELEASE:
                decisions.add(h)
                if words[h] != template[h][:RELEASE]:
                    cuts[h] = int(bank.credit[h] + bank.debit[h])
                    advance_reserved(bank, {h: 9}, limit=0)
        if len(words[47]) == END:
            assert all(len(v) == END for v in words.values())
            break
        assert not bank.settled
    result = dict(words=since(bank, start), grantsAtVersion=cuts)
    bank.advance()
    assert bank.settled
    return result, words


def run(held):
    result = {}
    for seed in (1502, 1503) if held else (1501,):
        archive = source_archive(seed)
        cold = Settlement(
            prepare(202, seed=seed, stock=4, reverse_priority=True)
        ).advance()
        for m in range(16):
            source = settle(cold, grants(m, PAIRS, "location"))
            assert (
                since(source, checkpoint(cold))
                == archive["modes"]["location"]["runs"][str(m)]["words"]
            )
            quiet, template = run_arm(source, False, (), {})
            modes = {"quiet": quiet}
            for k in range(4):
                enabled = [h for i, h in enumerate(TARGETS) if k >> i & 1]
                modes[str(k)], _ = run_arm(source, True, enabled, template)
            if m == 0:
                check, _ = run_arm(source, False, TARGETS, template)
                assert check == quiet
            result[f"{seed}/{m}"] = modes
    return result


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    ap.add_argument("--held", action="store_true")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Assertions required")
    raw = json.dumps(run(args.held), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / ("held-two-targets.json.gz" if args.held else "two-targets.json.gz")
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "One continuous two-target call with all four combinations of distant responders verified."
    )
