"""Read the full continuing Level 5 books on the actual fourth source-transfer test."""

import argparse
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
sys.path.insert(0, str(LAW))
from engine import Settlement, native, View, FIELDS  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402
from opening import prepare  # noqa: E402

OLD = run_path(str(HERE.parents[1] / "read.py"))
LAB = (1574, 1573, 834, 839, 857, 1569, 1571)
CONTROL = (4097, 0, 10)
ROSTER = LAB + CONTROL


def local(b, u):
    return dict(
        credit=int(b.credit[u]),
        debit=int(b.debit[u]),
        hand=int(b.hand[u]),
        stock=int(b.stock[u]),
        labels=int(b.mask[u]),
        pages=b.page[u].tolist(),
        marks=b.known[u].tolist(),
    )


def capture():
    print("Settling complete Level 5 opening", flush=True)
    start = Settlement(prepare(5, placement=1, seed=87491, stock=4)).advance()
    assert start.settled and start.debit.sum() == 83561081
    baseline = {str(u): local(start, u) for u in ROSTER}
    retained = {}
    archive = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )
    q = OLD["METER"]["weights"]()
    arms = ("original", "same", "opposite", "zero")
    courier = run_path(str(HERE / "courier.py"))
    excluded = set()
    for key in arms:
        candidate, time, *_ = OLD["flight"](archive["arms"][key], q)
        end = next(
            i
            for i, u in enumerate(candidate)
            if i and u == 1574 and time[i - 1][1] == 2320
        )
        # Select one path for all controls. Earlier target marks along this route
        # must be old enough for the missing first report to remain detectable.
        shadow = start.known.copy()
        for i, (u, v) in enumerate(
            zip(candidate[:end], candidate[1 : end + 1], strict=True)
        ):
            shadow[v] = np.maximum(shadow[v], shadow[u])
            if v == 0 or v == start.a.bea:
                shadow[v, int(v == start.a.bea)] = time[i][1]
        excluded.update(map(int, np.flatnonzero(shadow[:, 1] > shadow[0, 1])))
    channel = courier["route"](start, excluded)
    print("Fixed reply route:", channel, flush=True)
    for label in arms:
        original = archive["arms"][label]
        path, dates, *_ = OLD["flight"](original, q)
        stop = next(
            i for i, u in enumerate(path) if i and u == 1574 and dates[i - 1][1] == 2320
        )
        selected = path[: stop + 1]
        donor = selected[0]
        child = reserve(start, [donor])
        advance_reserved(child, [donor], limit=0)
        events = {str(u): [] for u in ROSTER}
        for u, v, when in zip(selected, selected[1:], dates):
            before = int(child.debit[u])
            for _ in range(2):
                child.advance(limit=1)
                if child.debit[u] > before:
                    break
            assert (
                child.debit[u] == before + 1 == when[0] and child.credit[v] == when[1]
            )
            side = int(child.words(u)[-1]) % 8
            assert child.near[u, side] == v
            for endpoint, kind, peer in ((u, "paid", v), (v, "received", u)):
                if endpoint in ROSTER:
                    events[str(endpoint)].append([kind, peer, local(child, endpoint)])
        assert (child.stock > 1)[:-1].nonzero()[0].tolist() == [1574]
        totals = Counter(selected[:-1]) + Counter(selected[1:])
        for u, n in totals.items():
            cut = start.credit[u] + start.debit[u]
            assert (
                child.words(u)[cut:].tobytes()
                == bytes.fromhex(original["books"][str(u)][3])[:n]
            )
        report = {}
        for u in ROSTER:
            # This is the public journal API, including all absolute ordinals and local grant reports.
            payload = json.dumps(
                list(child.journal(u)), sort_keys=True, separators=(",", ":")
            ).encode()
            report[str(u)] = dict(
                final=local(child, u),
                journal=sha256(payload).hexdigest(),
                entries=int(child.credit[u] + child.debit[u]) + 1,
                events=events[str(u)],
            )
        replies = {
            name: courier["report"](
                child, channel, name == "fromTarget", reserve, native, View, FIELDS
            )
            for name in ("fromTarget", "refill")
        }
        print(
            label,
            {n: r["receipt"]["latestForeignCredit"] for n, r in replies.items()},
            flush=True,
        )
        retained[label] = dict(donor=donor, cut=stop, local=report, couriers=replies)
        print(
            label,
            stop,
            report["1574"]["final"]["marks"],
            report["4097"]["final"]["marks"],
            flush=True,
        )
        del child
    return dict(baseline=baseline, arms=retained, courier=channel, bea=int(start.a.bea))


if __name__ == "__main__":
    assert __debug__
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    data = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
