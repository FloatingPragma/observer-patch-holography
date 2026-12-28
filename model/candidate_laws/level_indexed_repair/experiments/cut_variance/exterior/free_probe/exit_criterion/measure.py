"""Independently replay the first distinct equal-and-retained pair per opening."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from criterion import OPENINGS, forecast  # noqa: E402

sys.path.insert(0, str(HERE.parents[2]))
from acquire import Settlement, paid_words, prepare, settle  # noqa: E402


def measure(level, seed):
    bank = Settlement(
        prepare(level, seed=seed, stock=4, reverse_priority=True)
    ).advance()
    assert bank.settled and (bank.stock[bank.a.active] == 1).all()
    state = {
        h: dict(
            near=bank.near[h].tolist(),
            priority=bank.priority[h].tolist(),
            sent=bank.sent[h].tolist(),
            hand=int(bank.hand[h]),
            credit=int(bank.credit[h]),
            debit=int(bank.debit[h]),
        )
        for h in range(bank.a.sink)
        if bank.a.active[h]
    }
    counts, cases = forecast(state, bank.a.sink)
    doc = dict(sink=bank.a.sink, state=state)
    selected = cases[:1]
    remote = [case for case in cases if case[2] not in case[:2]]
    if remote and remote[0] not in selected:
        selected.append(remote[0])
    doc["audits"] = []
    for s, p, _, _ in selected:
        trials = {}
        for name, (first, second) in (("sourceFirst", (s, p)), ("probeFirst", (p, s))):
            cut = settle(bank, [first])
            end = settle(cut, [second])
            trials[name] = [paid_words(bank, cut), paid_words(cut, end)]
        doc["audits"].append(dict(launchers=[s, p], trials=trials))
    print(level, seed, counts["distinctLaunchers"], flush=True)
    return doc


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    raw = json.dumps(
        {f"{level}/{seed}": measure(level, seed) for level, seed in OPENINGS},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    path = HERE / "native.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(path.read_bytes()) == raw
