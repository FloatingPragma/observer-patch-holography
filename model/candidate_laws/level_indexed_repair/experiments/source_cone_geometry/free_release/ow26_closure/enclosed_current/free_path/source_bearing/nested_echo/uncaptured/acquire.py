"""Ordinary native prepayments, then one independently funded science grant."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SETUP = run_path(str(HERE.parent / "acquire.py"))
NATIVE = SETUP["A"]
FLIGHT = SETUP["FLIGHT"]
GRAVITY = run_path(str(HERE.parents[1] / "forks.py"))


def payment(parent, funds, reverse=False):
    bank = NATIVE["reserve"](parent, funds)
    NATIVE["advance_reserved"](bank, funds, reverse=reverse)
    assert bank.settled and not bank.remaining
    cut = parent.credit + parent.debit
    words = {
        str(int(v)): bank.words(v)[int(cut[v]) :].tobytes().hex()
        for v in np.flatnonzero(bank.credit + bank.debit != cut)
    }
    for u, n in funds.items():
        start = int(cut[u])
        assert bank.funding_log[u, start][-1] == n
    return bank, words


def main():
    if (
        not __debug__
        or sys.argv[1:2] not in (["calibration"], ["held"])
        or sys.argv[2:] not in ([], ["--record"])
    ):
        raise SystemExit("Choose calibration or held. --record writes a new archive.")
    mode = sys.argv[1]
    if mode == "held":
        assert (HERE / "forecast.json").is_file()
    active = SETUP["opening"]()
    paths, _ = GRAVITY["flights"]()
    path = paths["202/1477", 96, 9, 5]
    assert (
        path[-1] == 329
        and active.stock[329] == 0
        and all(active.stock[u] == 1 for u in path[:-1])
    )
    quiet = max(
        int(u)
        for u in np.flatnonzero(active.a.active)
        if not active.stock[u]
        and not active.credit[u]
        and not active.debit[u]
        and u not in path
    )
    programs = {f"{u}/{n}": {u: n} for u in sorted(set(path[:-1])) for n in (1, 3, 12)}
    programs.update(
        blank={}, clocks={9: 75, 18: 57}, catcher={329: 1}, remote={quiet: 1}
    )
    trials, used = {}, set(path) | {quiet}
    for name, funds in programs.items():
        bank, old = payment(active, funds)
        if mode == "calibration":
            words = old
            fundings = {
                u: [int(active.credit[u] + active.debit[u]), n]
                for u, n in funds.items()
            }
        else:
            _, words = payment(bank, {9: 1})
            alt, _ = payment(active, funds, True)
            assert payment(alt, {9: 1}, True)[1] == words
            fundings = {9: [int(bank.credit[9] + bank.debit[9]), 1]}
        used.update(map(int, words))
        trials[name] = [fundings, words]
    roster = {
        u: [active.a.near[u].tolist(), active.a.priority[u].tolist()]
        for u in sorted(used)
    }
    result = {
        "remote": quiet,
        "sink": active.a.sink,
        "roster": roster,
        "trials": trials,
    }
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / (mode + ".json.gz")
    if sys.argv[2:]:
        with archive.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(mode, len(trials), "ordinary native purchases verified")


if __name__ == "__main__":
    main()
