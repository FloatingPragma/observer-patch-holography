"""Fresh blind comparisons on the B bench and untouched Level 2 spheres."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fork.py"))
S, A, LAB, SOURCE, P, OLD = (F[k] for k in ("S", "A", "LAB", "SOURCE", "P", "OLD"))
Z, N = A["Z"], A["N"]
from opening import prepare  # noqa: E402


def blind(base, ids, old, cap, backwards):
    bank, _ = F["bench"](base, ids, old, cap, "flight", backwards)
    doors = {u: list(P.chart(u)) for u in ids if not P.drain(u//2)}
    science, ladder = A["menu"](doors)
    trials = []
    inlet = list(map(int, bank.b.priority[ids[Z]]))
    for t in science:
        series = []
        low, high = 3, 14
        while low < high:
            m = (low+high)//2
            settings = A["settings"](t) | A["settings"](ladder[m])
            row = F["run"](bank, settings, Z, 1, backwards)
            series.append([m, row])
            word = bytes.fromhex(row["books"][str(Z)])
            if word[3] >= 3:
                low = high = m
            elif inlet[word[2]-3] == ids[N]:
                high = m-1
            else:
                low = m+1
        trials.append(series)
    return trials


def natural(seed, reverse):
    mesh = prepare(2, placement=1, seed=seed, stock=4)
    bank = P.Settlement(mesh).advance(reverse=reverse)
    assert bank.settled
    cuts = bank.credit + bank.debit
    workers = list(map(int, np.flatnonzero(mesh.active)))
    book = {}
    for u in workers:
        row = {}
        for dose in (1, 2):
            grant = {u: dose}
            trial = P.advance_reserved(P.reserve(bank, grant), grant, reverse=reverse)
            assert trial.settled and not trial.remaining
            logs = {str(v): trial.words(v)[cuts[v]:].tobytes().hex()
                    for v in np.flatnonzero(trial.credit + trial.debit != cuts)}
            if dose == 1:
                row["single"] = logs
            else:
                row["double"] = logs[str(u)]
                row["digest"] = sha256(json.dumps(logs, sort_keys=True).encode()).hexdigest()
        book[str(u)] = row
    return dict(near=bank.near.tolist(), priority=bank.priority.tolist(), sink=mesh.sink,
                cuts=cuts.tolist(), trials=book)


def main(record):
    load = SOURCE["READ"]["load"]
    old = load(OLD / "books.json.gz")
    cap = load(OLD.parents[1] / "books.json.gz")
    data = {}
    for p in (0, 1):
        for width, earlier in ((11, 3), (13, 5)):
            base, ids = LAB["REST"]["opening"](width, p, "normal", True)
            for reverse in (0, 1):
                key = f"{earlier}/{p}/{reverse}"
                trial = blind(base, ids, old[key], cap[key], reverse)
                assert data.setdefault(str(p), trial) == trial
        print("Blind", p, flush=True)
    for seed in (1477, 2026):
        trial = natural(seed, False)
        assert trial == natural(seed, True)
        data[str(seed)] = trial
        print("Natural", seed, flush=True)
    path = HERE / "transfer.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest(), path.stat().st_size)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
