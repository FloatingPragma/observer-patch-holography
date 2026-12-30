"""Date the actual A capture, run the common meter and optionally report X's memory."""

from collections import Counter
import ctypes
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
P = BASE["P"]
from engine import FIELDS, View, native  # noqa: E402 -- loaded by the parent experiment

A, B, M, W, K, F, G = (BASE[name] for name in ("A", "B", "M", "W", "K", "F", "G"))
X, L, R = F[-2], 32676876, F[-3]
D, T, PROBE_B = 32676891, 32676884, 32674325


def shot(base, ids, caught, age, bid, report, *, ack=False):
    watch, motor = (D, T) if ack else (X, L)
    hands = base.a.hand.copy()
    for path in (G,) if caught else (F, G):
        for u in path[:-1]:
            hands[ids[u]] = (int(hands[ids[u]]) + 1) % 3
    opening = P.Settlement(replace(base.a, hand=hands)).advance()
    # Keep one unspent reservation for the externally collected reference apparatus.
    funds = Counter({motor: 20, PROBE_B: 1, M: bid + 1, K: 1, B: 1})
    if ack:
        funds[A] += 4
        funds[D] += 1 + int(report)
    else:
        funds[X] += 3 + int(report)
    if caught:
        funds[F[0]] += 1
    else:
        funds[M] -= 1
        funds[A] += 1
    bank = P.reserve(opening, {ids[u]: v for u, v in funds.items()})
    view = View(*(getattr(bank, field).ctypes.data for field in FIELDS))
    roster = {}
    stages = {}

    def begin():
        return bank.credit + bank.debit

    def save(name, cut):
        words = {}
        for i in np.flatnonzero(cut != begin()):
            u = 2 * bank.a.names[i // 2] + int(i) % 2
            assert bank.a.near[i].max() < bank.a.sink
            roster[str(u)] = [
                list(P.chart(u)),
                [
                    2 * bank.a.names[j // 2] + int(j) % 2
                    for j in bank.a.priority[i]
                    if j >= 0
                ],
            ]
            words[str(u)] = bank.words(i)[int(cut[i]) :].tobytes().hex()
        stages[name] = words

    def grant(u, n=1):
        P.advance_reserved(bank, {ids[u]: n}, limit=0)

    def collect_at(u):
        assert bank.stock[ids[u]] > 0
        bank.stock[ids[u]] -= 1
        bank.stock[bank.a.sink] += 1

    def issue(u, collect=False):
        i = ids[u]
        side = int(bank.hand[i])
        v = P.chart(u)[side]
        arr = np.asarray([i], dtype=np.int32)
        assert (
            native().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                arr.ctypes.data,
                1,
            )
            == 0
        )
        if collect:
            collect_at(v)
        return v

    def pilot(name, count):
        cut = begin()
        for _ in range(count):
            grant(motor, 3)
            assert {issue(motor, collect=True) for _ in range(3)} == set(P.chart(motor))
        save(name, cut)

    def free(name, donations):
        cut = begin()
        if donations:
            for u, n in donations.items():
                grant(u, n)
            bank.advance()
        save(name, cut)

    grant(motor)  # The previously vacant clock motor needs its first resident.
    pilot("before", 6 - age)
    free("capture", {F[0]: 1} if caught else {})
    if ack:
        cut = begin()
        grant(A, 4)
        assert issue(A, collect=True) == 32676893
        assert issue(A, collect=True) == X
        if caught:
            collect_at(A)
        assert issue(A, collect=True) == D
        if not caught:
            collect_at(A)
        assert bank.stock[ids[A]] == int(caught) and bank.hand[ids[A]] == hands[ids[A]]
        save("ack", cut)
    pilot("inside", age)
    bank.advance()
    # Scheduler visit totals are not dates; only parity and quiescence are read.
    state = {
        field: getattr(bank, field).copy()
        for field in FIELDS
        if field not in ("tape", "progress", "near", "priority", "start")
    }
    state["service"] = [int(bank.progress[0]) % 2, int(bank.progress[1])]
    state["remaining"] = dict(bank.remaining)
    state["admissions"] = bank.funding_log.copy()
    local = {
        str(2 * bank.a.names[i // 2] + int(i) % 2): bank.words(i).tobytes().hex()
        for i in np.flatnonzero(begin())
    }

    if ack:
        free("probe", {D: 1, PROBE_B: 1})
    else:
        cut = begin()
        grant(X, 3)
        assert [issue(X, collect=True), issue(X, collect=True), issue(X)] == [R, L, A]
        save("release", cut)
        free("probe", {PROBE_B: 1})
    free("bid", {M: bid} if bid else {})
    free("close", {K: 1})
    free("restore", {B: 1, M if caught else A: 1})

    if report:
        assert caught
        names = (
            ("before", "capture", "ack", "inside", "probe")
            if ack
            else ("before", "capture", "inside", "release")
        )
        tape = bytes.fromhex(
            "".join(stages[name].get(str(watch), "") for name in names)
        )
        marker = 3 + roster[str(watch)][1].index(motor)
        release = P.chart(watch).index(A)
        if ack:
            i = tape.index(3 + roster[str(watch)][1].index(A))
            j = tape.index(release)
        else:
            i, j = (k for k, op in enumerate(tape) if op == release)
        memory = tape[i + 1 : j].count(marker)
    else:
        memory = 0
    cut = begin()
    if report and memory % 2:
        grant(watch)
        assert issue(watch) == (32676874 if ack else R)
    save("report", cut)
    return stages, roster, state, local


def run(ack=False):
    panels = []
    for rev in (False, True):
        small = {}
        for width in (3, 4):
            base, ids = BASE["opening"](width, rev, "normal", True)
            refs = {}
            rows, roster, quiet = {}, {}, {}
            for caught in (False, True):
                for bid in (0, 1, 2):
                    report = caught and bid == 1
                    for age in range(7):
                        stages, names, state, local = shot(
                            base, ids, caught, age, bid, report, ack=ack
                        )
                        if ack and report:
                            off, _, _, _ = shot(
                                base, ids, caught, age, bid, False, ack=True
                            )
                            assert all(
                                stages[k] == v for k, v in off.items() if k != "report"
                            )
                            quiet[str(age)] = off["report"]
                        roster.update(names)
                        opening = refs.setdefault((caught, bid), (state, local))
                        for key in state:
                            assert np.array_equal(state[key], opening[0][key]), (
                                key,
                                age,
                            )
                        differed = {
                            u
                            for u in local.keys() | opening[1].keys()
                            if local.get(u) != opening[1].get(u)
                        }
                        expected = {str(D)} if ack else ({str(X)} if caught else set())
                        assert differed == (expected if age else set())
                        rows[f"{int(caught)}/{bid}/{age}"] = stages
            panel = dict(roster=roster, rows=rows)
            if ack:
                panel["historian_off"] = quiet
            if width == 3:
                small = panel
            else:
                assert small == panel
        panels.append(small)
    return panels


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ack", action="store_true", help="Use the acknowledged A hold."
    )
    parser.add_argument("--record", action="store_true", help="First acquisition only.")
    options = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    data = json.dumps(run(options.ack), sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / ("ack.json.gz" if options.ack else "books.json.gz")
    if options.record:
        with dst.open("xb") as stream:
            stream.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == data
    count = 196 if options.ack else 168
    print(f"{count} native trials reproduced on two collars.")
