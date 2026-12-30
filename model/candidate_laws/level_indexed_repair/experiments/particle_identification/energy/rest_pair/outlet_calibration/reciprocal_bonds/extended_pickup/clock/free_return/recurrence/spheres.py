"""Release each donor on its unmodified complete sphere and save the local books."""

import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "continuation.py").is_file())
sys.path.insert(0, str(LAW))


def panel(level):
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    opening = prepare(level, placement=1, seed=1477, stock=4)
    bank = Settlement(opening).advance()
    workers = np.flatnonzero(opening.active)
    cuts = bank.credit + bank.debit
    trials = {}
    for n in workers:
        for dose in (1, 2):
            programme = {int(n): dose}
            fork = advance_reserved(reserve(bank, programme), programme)
            assert fork.settled
            trials[f"{n}/{dose}"] = {
                "books": {
                    str(u): fork.words(u)[cuts[u] :].tobytes().hex()
                    for u in np.flatnonzero(fork.credit + fork.debit != cuts)
                },
                "end_sink": int(fork.stock[-1]),
            }
    return dict(
        sink=opening.sink,
        near=bank.near.tolist(),
        priority=bank.priority.tolist(),
        opening=bank.stock.tolist(),
        credit=bank.credit.tolist(),
        cuts=cuts.tolist(),
        trials=trials,
    )


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    raw = json.dumps(
        {lvl: panel(lvl) for lvl in (0, 1)}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "spheres.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced every donor on both complete settled spheres.")


if __name__ == "__main__":
    main()
