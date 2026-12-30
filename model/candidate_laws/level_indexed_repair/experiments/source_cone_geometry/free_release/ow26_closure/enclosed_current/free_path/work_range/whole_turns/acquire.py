"""Pay the warm-up and held purchases on independent copies of the native bank."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[2] / "acquire.py"))


def pay(bank, sites, grants, reverse):
    child = LAB["reserve"](bank, grants)
    LAB["advance_reserved"](child, grants, reverse=reverse)
    assert child.settled and not child.remaining
    cut = bank.credit + bank.debit
    funded = {}
    for u, units in grants.items():
        if units:
            mark = int(cut[u])
            assert child.funding_log[u, mark] == (
                *getattr(bank, "funding_log", {}).get((u, mark), ()),
                units,
            )
            funded[str(u)] = [mark, units]
    return child, {
        "funded": funded,
        "books": [child.words(u)[int(cut[u]) :].tobytes().hex() for u in sites],
    }


def opening(level, seed, spec):
    mesh = LAB["prepare"](level, seed=seed, reverse_priority=(seed == 2026))
    sites = spec["sites"]
    sink = mesh.sink
    active = np.zeros_like(mesh.active)
    active[sites] = True
    doors = np.full_like(mesh.near, sink)
    ports = np.full_like(mesh.priority, -1)
    for u, predicted in zip(sites, spec["doors"], strict=True):
        doors[u] = [int(v) if active[v] else sink for v in mesh.near[u]]
        assert doors[u].tolist() == [sink if v == -1 else v for v in predicted]
        peers = [int(v) for v in mesh.priority[u] if v >= 0 and active[v]]
        ports[u, : len(peers)] = peers
    mount = replace(
        mesh,
        active=active,
        stock=active.astype(np.int32),
        mask=np.zeros_like(mesh.mask),
        near=doors,
        priority=ports,
    )
    start = LAB["Settlement"](mount).advance()
    reverse = seed == 2026
    ready, warm = pay(start, sites, dict.fromkeys(sites, 1), reverse)
    return ready, warm, ports[sites].tolist()


def trial(level, seed, spec):
    ready, warm, inlets = opening(level, seed, spec)
    sites, reverse = spec["sites"], seed == 2026
    trials = {}
    for name, forecast in spec["runs"].items():
        grants = dict(zip(sites[:4], forecast["dose"], strict=True))
        _, trials[name] = pay(ready, sites, grants, reverse)
    _, trials["one"] = pay(ready, sites, {0: 1}, reverse)
    return {"inlets": inlets, "warm": warm, "runs": trials}


def main():
    cfg = json.loads((HERE / "forecast.json").read_text())
    archive = {}
    for key, spec in cfg.items():
        level = int(key.split("/")[0])
        for seed in (1477, 2026):
            archive[f"{key}/{seed}"] = trial(level, seed, spec)
            print(key, seed, flush=True)
    raw = json.dumps(archive, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "held.json.gz"
    if sys.argv[1:] == ["--record"]:
        with path.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    elif sys.argv[1:]:
        raise SystemExit("Use --record only for the initial acquisition.")
    assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
