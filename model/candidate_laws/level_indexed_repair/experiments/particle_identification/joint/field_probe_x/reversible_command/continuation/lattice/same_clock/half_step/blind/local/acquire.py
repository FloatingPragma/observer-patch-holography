"""Native inquiry launch on N's own outgoing contact, preserving the total budget."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
BLIND = run_path(str(HERE.parent / "acquire.py"))
RIG = BLIND["RIG"]
N, W, P, Z = CREW = RIG["CREW"]
SITE = BLIND["BASE"]["ID"]
OUT = HERE / "books.json.gz"


def run(base, chart, d, e, setting, order):
    scope = list(map(int, chart))
    engine = RIG["LAB"]
    b = engine["clone"](base.b, base.ids, space=256, roster=scope)
    b.front = np.pad(b.front, ((0, 0), (0, 256)))
    trial = engine["Lab"](b, base.ids)
    assert not b.mask.any()
    offsets = {
        str(u): [int(a[base.ids[u]]) for a in (b.debit, b.credit)] for u in scope
    }
    events = []
    independent = setting in ("14", "15")
    budget = 2 if independent else int(setting[-1])
    issued = 0

    def give(u, n):
        i = trial.ids[u]
        events.append([u, n, int(b.debit[i]), int(b.credit[i])])
        trial.funds(u, n)

    def after_issue(u):
        nonlocal issued
        if u == N and b.debit[trial.ids[u]] == 42 and budget:
            give(N, budget)
            issued += budget

    def after_receipt(u):
        if not independent:
            return
        c = b.credit[trial.ids[u]]
        if u == N and c == 16:
            give(u, 3)
        if u == N and c == 17:
            give(u, 1)
        if u == SITE[e] and c == 14:
            give(u, 1)
        if u == SITE[d] and c == 1 + int(setting):
            give(u, 1)

    lead = "WN" + d + e + "N" * 21
    if independent:
        rest = "N" * 18 + "W" * 6
    else:
        rest = (
            "NN"
            + (e + d + "N" if setting.startswith("early") else e + "N" + d)
            + "N" * 21
            + "W" * 6
        )

    for c in lead + rest + "N" * 6:
        if c == "N" and issued and not independent:
            issued -= 1
            continue
        give(SITE[c], 1)
        while True:
            u = next((x for x in order if b.stock[trial.ids[x]] > 1), None)
            if u is None:
                break
            trial.command([trial.ids[u]])
            ticket = trial.ticket(u)
            events.append(ticket)
            after_issue(u)
            after_receipt(ticket[1])
    assert independent or not issued
    words = {
        str(u): b.words(trial.ids[u])[sum(offsets[str(u)]) :].tobytes().hex()
        for u in scope
    }
    return dict(events=events, words=words, end=RIG["snapshot"](trial), offsets=offsets)


def acquire():
    prior = BLIND["BASE"]["TEST"]["LAB"]["read"]("books.json.gz")
    records = {}
    for width, sense in ((5, 1), (6, -1)):
        k = f"{width}/{sense}"
        flight, (cut,) = RIG["FORK"]["catch"](width, sense, P, True, stop_numbers=(7,))
        base, setup = RIG["commissioned"](cut, N)
        assert json.loads(json.dumps(flight)) == prior[k]["flight"]
        assert json.loads(json.dumps(setup)) == prior[k]["preparation"]
        records[k] = {}
        for mode in (
            "advance0",
            "advance1",
            "advance2",
            "early0",
            "early2",
            "14",
            "15",
        ):
            records[k][mode] = [
                {
                    d: run(base, prior[k]["chart"], d, e, mode, order)
                    for d, e in ("PZ", "ZP")
                }
                for order in (CREW, CREW[::-1])
            ]
        print(k, flush=True)
    return json.dumps(records, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    raw = acquire()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(compress(raw, compresslevel=9, mtime=0))
    assert raw == decompress(OUT.read_bytes())
    print(sha256(raw).hexdigest())
