"""Acquire complete books on the registered Level 0 releases."""

import argparse
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[5]))
from model.candidate_laws.level_indexed_repair import (  # noqa: E402
    VERSION, Settlement, advance_reserved, prepare, reserve,
)


def purchase(cold, payer, count, bulk, reverse):
    trial = reserve(cold, {payer: count})
    batch = {payer: count if bulk else 1}
    for _ in range(1 if bulk else count):
        advance_reserved(trial, batch, reverse=reverse)
        assert trial.settled
    assert not trial.remaining and (trial.stock[:38] == 1).all()
    return dict(digest=trial.fingerprint(), source=payer, count=count, bulk=bulk,
                tape=[trial.words(u)[len(cold.words(u)):].tobytes().hex() for u in range(38)])


def release(seed, reverse):
    options = dict(level=0, seed=seed, placement=1, stock=4,
                   reverse_priority=(seed == 63429))
    a = prepare(**options)
    assert a.active[:38].all() and a.active.sum() == 38
    cold = Settlement(a).advance(reverse=reverse)
    assert cold.settled and (cold.stock[:38] == 1).all()
    if seed == 63427:
        probes = {9, 21, 3}
        for c in (9, 21, 3):
            probes.update(map(int, a.near[c]))
        probes.remove(6)
        trials = [purchase(cold, s, 6480, True, reverse) for s in sorted(probes)]
    else:
        trials = [purchase(cold, 6, 3*6480, bulk, reverse) for bulk in (False, True)]
    return dict(law=VERSION, options=options, sink=a.sink,
                graph=a.near[:38].tolist(), intake=a.priority[:38].tolist(),
                names=[a.address(u) for u in range(38)], digest=cold.fingerprint(),
                opening=[cold.words(u).tobytes().hex() for u in range(38)],
                trials=trials)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create missing books")
    options = parser.parse_args()
    for seed in (63427, 63428, 63429):
        data = release(seed, False)
        assert data == release(seed, True)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        target = HERE / f"{seed}.json.gz"
        if options.record and not target.exists():
            with target.open("xb") as file:
                file.write(compress(raw, mtime=0))
        assert raw == decompress(target.read_bytes())
        print(seed, sha256(raw).hexdigest(), target.stat().st_size, flush=True)
