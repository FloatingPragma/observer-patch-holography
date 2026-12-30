"""Two calibrations and three clocks on successive cuts of one bank."""

import argparse
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE / "move.py"))
S = M["S"]
FIXED = {12: 27, 46: 27, 69: 44, 27: 12, 31: 46, 71: 46, 67: 44,
         5: 0, 0: 7, 7: 0, 3: 10, 10: 3}


def pulse(bank, u, reverse):
    cut = int(bank.credit[u]+bank.debit[u])
    end, books, amounts = S["spend"](bank, {u: 97}, reverse)
    assert end.funding_log[u, cut][-1] == 97 and amounts == {str(u): 97}
    assert end.settled
    return end, dict(buyer=u, cut=cut, books=books)


def launch(bank, aim, reverse):
    settings = FIXED | {44: aim}
    budget = {u: 2+int(u in (12, 46)) for u in settings}
    budget[12] += 1  # journal capacity, never admitted
    b = S["Q"]["reserve"](bank, budget)
    expected = []
    for u, v in settings.items():
        last = next(i for i in reversed(b.words(u)) if i < 3)
        j = (int(last)+1) % 3
        while b.near[u, j] != v:
            expected.append([u, int(b.near[u, j])])
            j = (j+1) % 3
    paid, actions = S["turn"](b, settings.items())
    assert [[u, v] for (u, _, _), v in actions] == expected
    assert np.array_equal(b.stock[:b.a.sink], bank.stock[:b.a.sink])
    cut = b.credit+b.debit
    grants = [S["Q"]["admit"](b, u, 1) for u in (12, 46)]
    assert np.array_equal(b.credit+b.debit, cut) and b.remaining[12] >= 1
    clock = [int(b.credit[u]) for u in (12, 27, 207)]
    a = replace(b.a, stock=b.stock.copy(), hand=b.hand.copy(), mask=b.mask.copy())
    replay = S["A"]["Settlement"](a).advance(reverse=not reverse)
    books = M["clear"](b, reverse)
    assert books == S["Q"]["words"](replay, np.zeros_like(replay.credit))
    return b, dict(aim=aim, clock=clock, paid=paid, actions=actions, grants=grants, books=books)


def history(bank, reverse):
    pulses, launches = [], []
    start = bank.credit+bank.debit
    for u in (46, 5):
        bank, row = pulse(bank, u, reverse)
        pulses.append(row)
    for aim in (27, 69, 67):
        bank, row = launch(bank, aim, reverse)
        launches.append(row)
    all_words = S["Q"]["words"](bank, start)
    for k, tape in all_words.items():
        assert tape == ("".join(r["books"].get(k, "") for r in pulses)
                        + "".join(r["paid"].get(k, "")+r["books"].get(k, "") for r in launches))
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in all_words}
    before = {u: [int(start[int(u)]), int(bank.credit[int(u)])-sum(
        op >= 3 for op in bytes.fromhex(raw))] for u, raw in all_words.items()}
    return dict(pulses=pulses, launches=launches, chart=chart, sink=bank.a.sink, before=before)


def main(record):
    data, reverse = [history(bank, rev) for bank, rev in S["openings"]()]
    assert data == reverse
    path = HERE / "serial.json.gz"
    if record:
        with path.open("xb") as f:
            raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            f.write(gzip.compress(raw, mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    main(parser.parse_args().record)
