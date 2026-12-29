"""Buy six directed job menus before and after a motor-dated return."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
API, STATIC, SMALL = (BASE[k] for k in ("API", "STATIC", "SMALL"))
PATHS = run_path(str(HERE.parents[1] / "read.py"))["BASE"]["read_archive"]
PAY = run_path(str(STATIC.parents[1] / "propagation/ordinary_front/work/acquire.py"))[
    "pay"
]


def windows(path):
    returns = [i for i, u in enumerate(path) if u == 0]
    return [
        j
        for j, (a, b) in enumerate(zip(returns, returns[1:]))
        if b - a == 6 and 6 not in path[: b + 1]
    ]


def trial(mesh, hands, ring, targets, science):
    sid = {v: i for i, v in enumerate(ring)}
    s, motor = ring[0], ring[6]
    stock = np.zeros_like(mesh.stock)
    stock[ring[:12]] = 1
    cold = API["S"].Settlement(replace(mesh, hand=hands, stock=stock)).advance()
    budget = 60
    bank = API["S"].reserve(cold, [motor] * (budget + 1) + ([s] if science else []))
    API["S"].advance_reserved(bank, [motor] * budget, limit=0)
    latest = max(targets) + 1
    gates, clocks, turns, retired = {}, {}, [], []
    boundaries = set(targets) | {i + 1 for i in targets}

    def prices():
        rows = []
        for u in ring[:6]:
            child = API["S"].reserve(bank, [u] * 3)
            jobs, spent = [], 0
            for _ in range(3):
                while (ticket := PAY(child, u)) is None:
                    API["S"].advance_reserved(child, [u], limit=0)
                    spent += 1
                v = int(mesh.near[u, ticket[2]])
                assert ticket[3] >= 3 and int(mesh.priority[v, ticket[3] - 3]) == u
                jobs.append([spent, sid[v], *map(int, ticket[2:])])
            rows.append(jobs)
        return rows

    for _ in range(160):
        old_motor = bank.debit[motor]
        old_debit = bank.debit[s]
        bank.advance(limit=1)
        if bank.debit[motor] != old_motor:
            assert bank.debit[motor] - old_motor == 3
            turns.append([int(bank.credit[s]), int(bank.debit[s])])
            for v in mesh.near[motor]:
                retired.append(
                    [
                        sid[int(v)],
                        int(bank.credit[v]),
                        int(bank.debit[v]),
                        int(bank.stock[v]),
                        int(bank.stock[mesh.sink]),
                    ]
                )
                assert bank.stock[v] >= 1
                bank.stock[v] -= 1
                bank.stock[mesh.sink] += 1
            if len(turns) == 1 and science:
                API["S"].advance_reserved(bank, [s], limit=0)
        if science:
            earlier_issues = int(bank.debit[s])
            credits = int(bank.credit[s]) - len(turns)
            if (
                earlier_issues == credits
                and len(turns)
                and credits in boundaries
                and str(credits) not in gates
            ):
                gates[str(credits)] = dict(clock=int(bank.credit[s]), prices=prices())
            if earlier_issues != old_debit:
                assert earlier_issues == old_debit + 1
                clocks[str(earlier_issues - 1)] = len(turns)
                if earlier_issues == latest + 1:
                    break
        elif len(turns) == budget // 3:
            break
    else:
        raise AssertionError("clocked gate did not finish")
    pages = {
        str(i): bank.words(u).tobytes().hex()
        for i, u in enumerate(ring)
        if bank.credit[u] + bank.debit[u]
    }
    assert sum(len(bytes.fromhex(v)) for v in pages.values()) == int(
        bank.credit.sum() + bank.debit.sum()
    )
    return dict(gates=gates, dates=clocks, pages=pages, turns=turns, retired=retired)


def capture(level):
    filename = "books.json.gz" if level == 202 else "small.json.gz"
    raw = json.loads(gzip.decompress((STATIC / filename).read_bytes()))
    paths = PATHS(filename)[0]["far/0"]
    if level == 202:
        mesh, ids, _ = API["LAB"]["apparatus"](4)
    else:
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
        ids = {u: u for u in raw["sites"]}
    ring = [ids[u] for u in raw["sites"]]
    hands = np.zeros_like(mesh.hand)
    hands[ring[:12]] = raw["initial"]
    cases = {}
    for index, (path, reported) in enumerate(
        zip(paths, raw["groups"]["far/0"], strict=True)
    ):
        chosen = windows(path)
        if chosen:
            modes = (
                ["native", "reversed"]
                if index in (0, 22, 73, 85, 152, 161)
                else ["native"]
            )
            for mode in modes:
                priority = mesh.priority.copy()
                if mode == "reversed":
                    priority[ring[0]] = priority[ring[0], ::-1]
                prepared = replace(mesh, priority=priority)
                cases[f"{index}/{mode}"] = trial(prepared, hands, ring, chosen, True)
                if index == 0:
                    cases[f"dark/{mode}"] = trial(prepared, hands, ring, chosen, False)
        for uid, words in reported.items():
            u = ring[int(uid)]
            hands[u] = (int(hands[u]) + sum(w < 3 for w in bytes.fromhex(words))) % 3
    return cases


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing archives.")
    for level in (1, 202):
        raw = json.dumps(capture(level), sort_keys=True, separators=(",", ":")).encode()
        path = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
        print(
            f"Level {level}: price sales, clock receipts and native science books reproduced.",
            flush=True,
        )
