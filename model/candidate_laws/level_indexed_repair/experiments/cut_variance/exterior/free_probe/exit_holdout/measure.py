"""Regenerate the enrolled openings and settle selected grants in both orders."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from holdout import OPENINGS, forecast  # noqa: E402

sys.path.insert(0, str(HERE.parents[2]))
from acquire import Settlement, paid_words, prepare, settle  # noqa: E402


def acquire(level, seed):
    bank = Settlement(
        prepare(level, seed=seed, stock=4, reverse_priority=True)
    ).advance()
    assert bank.settled and (bank.stock[bank.a.active] == 1).all()
    sites = {
        h: dict(
            near=bank.near[h].tolist(),
            priority=bank.priority[h].tolist(),
            credit=int(bank.credit[h]),
            debit=int(bank.debit[h]),
            hand=int(bank.hand[h]),
            sent=bank.sent[h].tolist(),
        )
        for h in range(bank.a.sink)
        if bank.a.active[h]
    }
    expected = forecast(sites, bank.a.sink)
    output = {}
    for s, cohort in expected.items():
        print(level, seed, s, cohort["counts"], cohort["selected"], flush=True)
        grants = {}
        for p in sorted(set(cohort["selected"].values())):
            trial = {}
            for name, (a, b) in (("sourceFirst", (s, p)), ("probeFirst", (p, s))):
                first = settle(bank, [a])
                both = settle(first, [b])
                trial[name] = [paid_words(bank, first), paid_words(first, both)]
            grants[p] = trial
        output[s] = grants
    return {"sites": sites, "sink": bank.a.sink, "audits": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run with assertions enabled")
    data = {f"{level}/{seed}": acquire(level, seed) for level, seed in OPENINGS}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "native.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert raw == gzip.decompress(archive.read_bytes())
