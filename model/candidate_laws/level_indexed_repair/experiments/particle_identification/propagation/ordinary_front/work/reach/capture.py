"""Acquire full ordinary journals' commitments and three paid local work comparisons."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import Settlement, assay, labels, prepare  # noqa: E402

NEAR, LAST, REMOTE = 4860, 1956, 5066
PILOT, PILOT_TICKET = 4845, 244


def observe(op, amount):
    source = op.sources[1]
    funds = op.stock.copy()
    funds[source] = amount
    bank = Settlement(replace(op, stock=funds))
    watches = {2: NEAR, 32: LAST, 65: NEAR, 66: NEAR, 679: LAST, 680: LAST}
    doors = op.priority[REMOTE].tolist()
    slot = doors.index(PILOT)
    pilot_side = op.near[PILOT].tolist().index(REMOTE)
    cuts = {}
    digest = sha256()
    last = bank.debit.copy()
    t = 0
    while not bank.settled:
        t += 1
        bank.advance(limit=1)
        digest.update((bank.debit - last)[(t - 1) % 2 : op.sink : 2].astype("u1"))
        last[:] = bank.debit
        wanted = [watches[t]] if t in watches else []
        if "pilot" not in cuts and bank.sent[PILOT, pilot_side] == PILOT_TICKET:
            wanted.append(REMOTE)
        for u in wanted:
            key = "pilot" if u == REMOTE else str(t)
            raw = bank.words(u)
            if key == "pilot":
                assert raw[-1] & 7 == 3 + slot and bank.credit[u] == 658
            cuts[key] = dict(
                at=t,
                station=u,
                credit=int(bank.credit[u]),
                issue=int(bank.debit[u]),
                price=assay(bank, u),
            )
    main = labels(op)
    sites = {NEAR, LAST, REMOTE, PILOT, main["J"], main["A"], main["B"]}
    sites.update(
        int(v) for u in (NEAR, LAST, REMOTE) for v in op.near[u] if v != op.sink
    )
    return dict(
        steps=t,
        payments=int(bank.debit.sum()),
        finalTape=sha256(bank.tape).hexdigest(),
        halfService=digest.hexdigest(),
        raw={u: bank.words(u).tobytes().hex() for u in sorted(sites)},
        cuts=cuts,
    )


def capture():
    op = prepare(202)
    return dict(
        sources=op.sources,
        initialHands=op.hand[: op.sink].astype("u1").tobytes().hex(),
        arms={amount: observe(op, amount) for amount in (0, 4)},
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. --record creates a missing archive.")
    file = HERE / "books.json.gz"
    data = json.dumps(capture(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print(
        "Both full native settlements, local journals and destructive work challenges agree."
    )
