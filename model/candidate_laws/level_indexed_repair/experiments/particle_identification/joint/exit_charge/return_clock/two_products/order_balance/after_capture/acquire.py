"""Admit A only after B's candidate has reached its catcher."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "continuation.py"))
S = LAB["S"]


def mounting(level, width, reverse):
    cold, ids, sites, roster = LAB["mounting"](level, width)
    if reverse:
        priority = cold.priority.copy()
        for row in priority:
            real = row >= 0
            row[real] = row[real][::-1]
        cold = type(cold)(replace(cold.a, priority=priority)).advance()
        by_id = {i: u for u, i in ids.items()}
        for u in sites:
            roster[u][1] = [by_id[j] for j in priority[ids[u]] if j >= 0]
    assert cold.settled and not (cold.credit + cold.debit).any()
    return cold, ids, sites, roster


def run(level, width, reverse):
    cold, ids, sites, roster = mounting(level, width, reverse)

    def panel(bank):
        return LAB["threshold_panel"](bank, ids, sites, roster)

    return forks(cold, ids, sites, roster, panel)


def forks(cold, ids, sites, roster, panel):

    def pay(bank):
        start = bank.credit + bank.debit
        bank.advance(limit=1)
        difference = bank.credit + bank.debit - start
        words = {
            u: bank.words(ids[u])[start[ids[u]]:].tobytes().hex()
            for u in sites if difference[ids[u]]
        }
        assert sum(len(s) // 2 for s in words.values()) == int(difference.sum())
        return words

    # No A reservation or conditional grant in the common prefix.
    a, b = [ids[sites[j]] for j in (3, 4)]
    bank = S.reserve(cold, [b, b])
    S.advance_reserved(bank, [b, b], limit=0)
    common = {}
    while not common and not bank.settled:
        common = pay(bank)
    assert bank.credit[ids[sites[10]]] == 1 and not bank.settled
    captured = panel(bank)
    rows = {}
    for programme in ("early", "late", "off", "meeting"):
        fork = S.reserve(bank, [])
        before, after = [], []
        while not fork.settled and (
            programme in ("late", "off") or (programme == "meeting" and not before)
        ):
            if words := pay(fork):
                before.append(words)
        if programme != "off":
            fork = S.reserve(fork, [a, a])
            S.advance_reserved(fork, [a, a], limit=0)
        while not fork.settled:
            if words := pay(fork):
                after.append(words)
        rows[programme] = dict(before=before, after=after, final=panel(fork))
    assert panel(bank) == captured
    return dict(sites=sites, roster=roster, cold=panel(cold), prefix=common,
                captured=captured, runs=rows)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = {}
    for level in (202, 1):
        data[level] = [run(level, 3, reverse) for reverse in (False, True)]
        if level == 202:
            assert data[level] == [run(level, 6, reverse) for reverse in (False, True)]
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("Both priorities, four continuations, two collars and whole Level 1 agree with archive.")
