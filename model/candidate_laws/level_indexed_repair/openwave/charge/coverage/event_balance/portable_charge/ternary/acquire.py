"""Buy the same first-door probe after each source program on three complete spheres."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "acquire.py"))
LAB, settle, reserve = (PARENT[k] for k in ("LAB", "advance", "reserve"))
mounted, tapes = PARENT["mounted"], PARENT["tapes"]

PROGRAMS = {
    "blank": (),
    "standard-a": (28,),
    "standard-b": (29,),
    "dark-a": (14,),
    "dark-b": (15,),
    "0": (0,),
    "1": (1,),
    "00": (0, 0),
    "11": (1, 1),
    "01": (0, 1),
    "10": (1, 0),
    "000": (0, 0, 0),
    "111": (1, 1, 1),
}


def date(bank):
    return bank.credit + bank.debit


def new_words(bank, ids, mark):
    return {k: v for k, v in tapes(bank, ids, mark).items() if v}


def panel(bank, ids):
    # Enroll only the reporting worker for every price measurement.
    out = {}
    for u in ids:
        trial = reserve(bank, [u])
        mark = date(trial)
        credit = int(trial.credit[u])
        assert mounted(trial, u) == 8
        assert not new_words(trial, ids, mark)
        settle(trial, [u], limit=0)
        assert trial.funding_log[u, int(mark[u])][-1] == 1
        assert mounted(trial, u) == 0
        out[str(u)] = [credit, new_words(trial, ids, mark)]
    return out


def acquire():
    result = {}
    for collector, (placement, _) in PARENT["PLACEMENTS"].items():
        cold = (
            LAB["native_open"](5007, False)
            if placement == 1
            else LAB["Settlement"](
                LAB["prepare"](0, placement=placement, seed=5007, stock=4)
            ).advance()
        )
        assert cold.a.fallback_collector == collector
        ids = [u for u in range(40) if cold.a.active[u]]
        programs = {}
        for key, seq in PROGRAMS.items():
            bank = reserve(cold, seq)
            records = []
            for s in seq:
                mark = date(bank)
                credit = int(bank.credit[s])
                settle(bank, [s])
                assert bank.settled and bank.funding_log[s, int(mark[s])][-1] == 1
                records.append(
                    {
                        "worker": s,
                        "sourceCredits": [credit, int(bank.credit[s])],
                        "words": new_words(bank, ids, mark),
                    }
                )
            assert all(bank.stock[u] == 1 for u in ids)
            programs[key] = {"sources": records, "probes": panel(bank, ids)}
        result[str(collector)] = programs
    return result


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--record", action="store_true", help="Create a missing receipt archive"
    )
    if not __debug__:
        raise SystemExit("Enable assertions.")
    record = cli.parse_args().record
    data = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "receipts.json.gz"
    if record and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "All three placements, source trials and separately funded prices reproduced."
    )
