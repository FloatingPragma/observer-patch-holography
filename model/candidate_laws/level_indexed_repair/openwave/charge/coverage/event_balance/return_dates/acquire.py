"""Acquire ordinary paid probing windows and read the two clocks carried by a grant."""

import argparse
import gzip
import json
from dataclasses import replace
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
OLD = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, advance, reserve = OLD["LAB"], OLD["advance"], OLD["reserve"]
date, mounted, records = OLD["date"], OLD["PROBE"]["mounted"], OLD["PROBE"]["records"]
N, R, HORIZON = 38, 35, 90


def packet(bank, u):
    return [int(bank.mask[u]), *map(int, bank.known[u]), *map(int, bank.page[u])]


def issue(bank, u):
    before = date(bank)
    payload = packet(bank, u)
    code = mounted(bank, u)
    assert code == 0
    return [u, records(bank, before), payload]


def hop_run(bank, source):
    """Allow only the unique mobile excess to buy its next physical payment."""
    advance(bank, [source], limit=0)
    events = []
    u = source
    while u < N:
        event = issue(bank, u)
        _, words, _ = event
        door = bytes.fromhex(words[str(u)])[0] & 7
        events.append(event)
        u = int(bank.near[u, door])
    return events


def frontier(bank):
    result = []
    for u in range(N):
        trial = reserve(bank, [u])
        credit, debit = int(trial.credit[u]), int(trial.debit[u])
        assert mounted(trial, u) == 8
        advance(trial, [u], limit=0)
        result.append([credit, debit, issue(trial, u)])
    return {
        "stations": result,
        "nextLane": int(bank.progress[0]) % 2,
        "idle": int(bank.progress[1]),
    }


def survey(base, source, extra):
    prefix = [source] + ([] if extra is None else [extra])
    bank = reserve(base, prefix + [R] * (HORIZON + 1))
    start = date(bank)
    for u in prefix:
        advance(bank, [u])
        assert bank.settled
    begin = date(bank)
    history = records(bank, start)
    for _ in range(HORIZON):
        advance(bank, [R])
        assert bank.settled
    probes = records(bank, begin)
    advance(bank, [R])
    marks = sorted(k for (u, k) in bank.funding_log if u == R and k >= int(begin[R]))
    assert len(marks) == HORIZON + 1
    return {"before": history, "probes": probes, "marks": marks}


def watch(cold):
    # Same mechanical opening with the public second clock journal mounted at 35.
    observed = LAB["Settlement"](replace(cold.a, bea=R)).advance()
    base, _ = OLD["prepare"](observed, [1] * 14)
    rows = []
    for source in (0, 1):
        b = reserve(base, [source] + [R] * 11)
        raw = []
        for u in [source] + [R] * 10:
            old = date(b)
            a = int(b.credit[R])
            advance(b, [u])
            n = int(b.credit[R])
            raw.append(
                [
                    int(old[R]),
                    int(date(b)[R]),
                    a,
                    n,
                    records(b, old),
                    b.front[1, a:n].tolist(),
                ]
            )
        advance(b, [R])
        rows.append(raw)
    return rows


def original_watch(base, source):
    sequence = [source] + [R] * 10
    trial = reserve(base, sequence)
    return [hop_run(trial, u) for u in sequence]


def report(base, order, send_early=None):
    bank = reserve(base, list(order) + [3] + [12] * 3 + [22] * 3)
    before = date(bank)
    witness = reserve(base, order)
    original = []
    for u in order:
        original.append(hop_run(witness, u))
        advance(bank, [u])
    assert bank.settled
    assert records(witness, before) == records(bank, before)
    assert frontier(witness)["stations"] == frontier(bank)["stations"]
    cut = frontier(bank)
    question = hop_run(bank, 3)
    assert int(bank.near[3, bytes.fromhex(question[0][1]["3"])[0] & 7]) == 12
    # The information used by the controller comes from the delivered 3→12 packet.
    early = question[0][2][1] == 115 if send_early is None else send_early
    answer = [hop_run(bank, 12) for _ in range(2 + int(early))]
    advance(bank, [22] * 3, limit=0)
    marker = [issue(bank, 22) for _ in range(3)]
    # The same third grant is released after the marker in the late arm.
    if not early:
        advance(bank, [12], limit=0)
    bank.advance()
    assert bank.settled and not bank.remaining
    return {
        "source": original,
        "cut": cut,
        "question": question,
        "answer": answer,
        "marker": marker,
        "total": records(bank, before),
    }


def acquire():
    cold = LAB["native_open"](5007, False)
    base, prep = OLD["prepare"](cold, [1] * 14)
    rows = {
        f"{s}/{e}": survey(base, s, None if e == -1 else e)
        for s in (0, 1)
        for e in range(-1, N)
    }
    return {
        "prep": prep,
        "initial": frontier(base),
        "survey": rows,
        "watch": watch(cold),
        "originalWatch": [original_watch(base, s) for s in (0, 1)],
        "reports": {
            f"{s}/{mode}": report(base, (s, 1 - s), setting)
            for s in (0, 1)
            for mode, setting in (("read", None), ("early", True), ("late", False))
        },
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions")
    record = parser.parse_args().record
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "receipts.json.gz"
    if record and not dest.exists():
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All 78 backgrounds, two dated watches and six report controls reproduced.")
