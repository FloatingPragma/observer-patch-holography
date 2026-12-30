"""Let Y receive the four task-price comparisons through native paid relays."""

from collections import deque
import ctypes
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE / "acquire.py"))
reader = run_path(str(HERE / "read.py"))
physical, prices = source["physical"], source["prices"]
View, FIELDS, native = (prices.__globals__[key] for key in ("View", "FIELDS", "native"))
chart = physical.chart
Y, IN = reader["Y"], reader["IN"]
PILOT = 32674328
METERS = [
    (reader["LP"], 0),
    (reader["LM"], 0),
    (reader["RP"], chart(reader["RP"]).index(reader["A"])),
    (reader["RM"], chart(reader["RM"]).index(reader["M"])),
]
GUARDED = set(chart(Y)) | {Y}


def witnesses(u, v):
    return sorted(
        z for z in chart(v) if z not in GUARDED | {u} and not physical.drain(z // 2)
    )


def route(origin):
    queue = deque([[origin]])
    seen = {origin}
    while queue:
        path = queue.popleft()
        u = path[-1]
        if u == IN:
            return list(zip(path, path[1:])) + [(IN, Y)]
        for v in sorted(chart(u)):
            if (
                v in seen
                or physical.drain(v // 2)
                or (v in GUARDED and v != IN)
                or not witnesses(u, v)
            ):
                continue
            seen.add(v)
            queue.append(path + [v])
    raise ValueError("No paid relay route")


def relay(cold, ids, sources, flip):
    bank = physical.reserve(cold, [ids[u] for u in sources])
    physical.advance_reserved(bank, [ids[u] for u in sources])
    assert bank.settled
    routes = [route(u) for u, _ in METERS]
    senders = {u for path in routes for u, v in path}
    senders |= {PILOT}
    senders |= {witnesses(u, v)[0] for path in routes for u, v in path if v != Y}
    lab = physical.reserve(bank, {ids[u]: 80 for u in senders})
    view = View(*(getattr(lab, k).ctypes.data for k in FIELDS))

    def pulse(u, v):
        sender = ids[u]
        job = ctypes.c_int32(sender)
        funds = 0
        for _ in range(8):
            result = native().mounted(
                ctypes.byref(view),
                lab.a.sink,
                lab.a.bea,
                lab.front.shape[1],
                ctypes.byref(job),
                1,
            )
            if result == 8:
                physical.advance_reserved(lab, [sender], limit=0)
                funds += 1
                continue
            assert result == 0
            if chart(u)[int(lab.words(sender)[-1])] == v:
                slot = int(lab.words(ids[v])[-1])
                assert 3 <= slot < 6 and lab.priority[ids[v], slot - 3] == sender
                return funds
        raise AssertionError("Target not paid in three turns")

    costs = [pulse(u, chart(u)[k]) for u, k in METERS]
    assert set(costs) <= {1, 3}
    start = int(lab.debit[ids[Y]] + lab.credit[ids[Y]])
    names = {i: u for u, i in ids.items()}

    def fresh(v, n):
        j = ids[v]
        result = []
        for k in lab.words(j)[n:]:
            assert 3 <= k < 6
            result.append(names[int(lab.priority[j, k - 3])])
        return result

    transcripts = []
    for index, (cost, path) in enumerate(zip(costs, routes, strict=True)):
        first = cost == 1
        history = []
        for step, (u, v) in enumerate(path):
            w = PILOT if v == Y else witnesses(u, v)[0]
            n = int(lab.debit[ids[v]] + lab.credit[ids[v]])
            # The pilot has its fixed middle appointment. A sender can pay
            # at either the first or the last appointment, according to its book.
            if flip and index == 3 and step == 0:
                first = not first
            if first:
                pulse(u, v)
            pulse(w, v)
            if not first:
                pulse(u, v)
            heard = fresh(v, n)
            assert sorted(heard) == sorted((u, w))
            history.append([v, *heard])
            first = heard[0] == u
        transcripts.append(history)
    return {"costs": costs, "routes": transcripts, "Y": fresh(Y, start)}


def run(width):
    out = {}
    for k in (0, 1):
        for gap, flip in ((0, 0), (1, 0), (0, 1)):
            cold, ids, _ = source["apparatus"](width, bool(k), bool(gap))
            for s, t in product(reader["LEFT"], reader["RIGHT"]):
                out[f"{k}/{gap}/{flip}/{s}/{t}"] = relay(
                    cold, ids, [u for u in (s, t) if u is not None], flip
                )
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    result = run(4)
    assert result == run(7)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "reports.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as fh:
            fh.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All 96 four-report acquisitions reproduce at both collar widths.")
