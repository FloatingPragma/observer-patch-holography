"""Acquire raw source and sequential probe windows with the unmodified native service."""
import argparse
import gzip
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from panel import DEPTHS, HERE, PROBE, SOURCE, classify, menu
from cycle import HELD, HISTORICAL

sys.path.insert(0, str(HERE.parents[6]))
from continuation import advance_reserved, reserve
from engine import Settlement
from opening import prepare


def words(bank, cut):
    return [bank.words(u)[int(cut[u]):].tobytes().hex() for u in range(38)]


def acquire(seed, reverse):
    opening = prepare(0, seed=seed, placement=1, stock=4, reverse_priority=reverse)
    cold = Settlement(opening).advance()
    n = 38
    assert cold.settled and sum(opening.active) == n and (cold.stock[:n] == 1).all()
    doors = [[n if v == opening.sink else int(v) for v in row] for row in cold.near[:n]]
    trials = {}
    if seed in HELD:
        _, known, rivals = classify(menu(doors, cold.hand[:n].tolist()))
        selected = {known} if known is not None else set()
        if rivals:
            selected.update(rivals[1])
        for dose in sorted(selected):
            bank = reserve(cold, {SOURCE: dose, PROBE: DEPTHS[-1]})
            cut = bank.debit + bank.credit
            advance_reserved(bank, {SOURCE: dose})
            assert bank.settled and (bank.stock[:n] == 1).all()
            source = words(bank, cut)
            probes = []
            for _ in range(DEPTHS[-1]):
                cut = bank.debit + bank.credit
                advance_reserved(bank, {PROBE: 1})
                assert bank.settled and (bank.stock[:n] == 1).all()
                probes.append(words(bank, cut))
            assert not bank.remaining
            trials[str(dose)] = {"source": source, "probes": probes}
    return {
        "doors": doors, "priority": cold.priority[:n].tolist(),
        "preparedHands": opening.hand[:n].tolist(), "cold": words(cold, [0] * n),
        "trials": trials,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    panel = {f"{s}/{'reversed' if r else 'standard'}": acquire(s, r)
             for s in HISTORICAL + HELD for r in (False, True)}
    raw = json.dumps(panel, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(f"{len(panel)} native openings and {sum(len(v['trials']) for v in panel.values())} held dose preparations.")
