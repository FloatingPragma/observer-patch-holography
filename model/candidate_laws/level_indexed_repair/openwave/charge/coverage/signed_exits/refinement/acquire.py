"""Read the cold paid contact chart and five independent native continuations."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

READER = run_path(str(HERE / "read.py"))


def collect():
    a = prepare(1, placement=1, seed=5007, stock=4)
    cold = Settlement(a).advance()
    workers = [u for u in range(a.sink) if a.active[u]]
    roster = {u: [a.near[u].tolist(), a.priority[u].tolist()] for u in workers}
    prior = {u: cold.words(u).tobytes() for u in workers}
    first = {u: READER["local"](prior[u], None)[1] for u in workers}
    witnesses = {u for u, (near, _) in roster.items() if a.sink in near}
    data = {
        "opening": [a.level, a.placement, a.seed, 4, a.fallback_collector],
        "homeNames": list(map(int, a.names)),
        "roster": roster,
        "cold": {u: word.hex() for u, word in prior.items()},
        "batches": {},
    }
    trials = {f"source{u}": {u: 25703} for u in (0, 1, 10, 11)}
    trials["five"] = {u: 1 for u in (86, 28, 11, 80, 82)}
    for name, grants in trials.items():
        bank = reserve(cold, grants)
        advance_reserved(bank, grants)
        assert bank.settled and all(int(bank.stock[u]) == 1 for u in workers)
        words = {u: bank.words(u)[len(prior[u]) :].tobytes() for u in workers}
        counts = {u: READER["local"](words[u], first[u])[0] for u in workers}
        READER["verify_payloads"](words, roster)
        clocks = {}
        for u, dose in grants.items():
            assert bank.funding_log[u, len(prior[u])] == (dose,)
            clocks[u] = [len(prior[u]), int(cold.credit[u]), int(bank.credit[u])]
        data["batches"][name] = {
            "grants": grants,
            "counts": counts,
            "sourceClocks": clocks,
            "words": {u: words[u].hex() for u in witnesses | set(grants)},
        }
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--record", action="store_true", help="Create the archive if absent."
    )
    record = parser.parse_args().record
    archive = HERE / "receipts.json.gz"
    data = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    if record and not archive.exists():
        with archive.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data
    print(
        "Whole Level 1 cold books, paired payloads and five funded trials reproduced."
    )
