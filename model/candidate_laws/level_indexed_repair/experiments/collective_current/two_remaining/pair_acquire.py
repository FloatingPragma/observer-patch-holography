"""Reproduce the two-reader experiment and find independent payment routes."""

from bisect import bisect_left
from collections import deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "pair_time.py"))


def record(run, h, v):
    rows = (row for row in run.journal(h) if row["kind"] == "credit")
    return [run.a.near[h].tolist().index(v), run.a.priority[h].tolist().index(v),
            run.words(h).tobytes().hex(), [row["latestForeignCredit"] for row in rows]]


class Tickets:
    """Trace a witness backwards through matched ordinals. Ignore all clock marks."""

    def __init__(self, run):
        self.run = run
        self.sites = {}

    def book(self, h):
        if h not in self.sites:
            raw = self.run.words(h).tobytes()
            positions = [[] for _ in range(6)]
            for k, op in enumerate(raw):
                positions[op % 8].append(k)
            self.sites[h] = raw, positions
        return self.sites[h]

    def path(self, origin, target, request, answer, credit):
        mesh = self.run.a
        queue = deque([(target, answer, [])])
        last = {}
        while queue:
            v, before, route = queue.popleft()
            if before <= last.get(v, -1):
                continue
            last[v] = before
            raw, indices = self.book(v)
            for slot, payers in enumerate(indices[3:]):
                number = bisect_left(payers, before)
                if not number:
                    continue
                u = int(mesh.priority[v, slot])
                door = mesh.near[u].tolist().index(v)
                word, positions = self.book(u)
                issue = positions[door][number-1]
                intake = payers[number-1]
                assert word[issue] >> 3 == raw[intake] >> 3
                chain = [(u, door, number, issue, intake)] + route
                if u == origin:
                    k = sum(bisect_left(rows, issue) for rows in positions[3:])
                    if k == credit:
                        assert issue > request and len(chain) >= 5
                        return chain
                else:
                    queue.append((u, issue, chain))
        raise AssertionError("No matching route for the reported advance")


def trace(run):
    result = []
    tickets = Tickets(run)
    for u, v in ((0, run.a.bea), (run.a.bea, 0)):
        a, b = [P["Reader"](record(run, h, k)) for h, k in ((u, v), (v, u))]
        cases = []
        counts = P["measure"](a, b, routes=cases)
        paths = []
        for pos, answer, credit, active in cases:
            chain = tickets.path(u, v, pos, answer, credit)
            paths.append([pos, answer, credit, active, chain])
        result.append([counts, paths])
    return result


def acquire(prepare, settlement):
    for seed in (1477, 74831):
        for level in range(3):
            for reverse in (False, True):
                a = prepare(level, seed=seed, reverse_priority=reverse)
                run = settlement(a).advance()
                assert run.settled
                replay = settlement(a).advance(reverse=True)
                assert replay.settled and replay.fingerprint() == run.fingerprint()
                pair = [record(run, h, k) for h, k in ((0, a.bea), (a.bea, 0))]
                for row, h, k in zip(pair, (0, a.bea), (a.bea, 0), strict=True):
                    assert row == record(replay, h, k)
                result = trace(run)
                print(seed, level, reverse, [(dict(t), len(ps)) for t, ps in result], flush=True)
                yield [seed, level, reverse, run.fingerprint(), pair, result]
                del run, replay


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    sys.path.insert(0, str(HERE.parents[2]))
    from engine import Settlement, VERSION, prepare

    assert VERSION == "level_indexed_repair/0.1"
    trials = list(acquire(prepare, Settlement))
    raw = json.dumps(trials, separators=(",", ":"), sort_keys=True).encode()
    if "--record" in sys.argv:
        with P["SAVED"].open("xb") as target:
            target.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(P["SAVED"].read_bytes()) == raw
    print(sha256(raw).hexdigest())
