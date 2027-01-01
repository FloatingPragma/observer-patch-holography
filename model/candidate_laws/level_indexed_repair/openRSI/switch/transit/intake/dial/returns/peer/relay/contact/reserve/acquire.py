"""Fund the station at a specified local intake close, then hold every other grant fixed."""

from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SETUP = run_path(str(HERE.parents[2] / "acquire.py"))
N = SETUP["NATIVE"]
LAB = N["LAB"]
ARM = SETUP["SOURCE"]["A"]
ROW = N["SOURCE"][ARM]
EXTRA = run_path(str(HERE.parent / "extra.py"))
STOPS = {69: (73, 82, 91), 96: (69, 81)}


def capture(reverse, *, orders=None, reference=None):
    physical = LAB["prepare"](202, seed=1477)
    stock = np.zeros_like(physical.stock)
    stock[list(LAB["layers"](physical))] = 1
    mesh, ix = N["swap"](
        replace(physical, stock=stock, mask=np.zeros_like(physical.mask)), 96, 69
    )
    assert (ix[96], ix[69]) == (0, mesh.bea)

    def key(funds):
        return {int(ix[u]): n for u, n in funds.items() if n}

    def clear(parent, grants):
        job = LAB["reserve"](parent, key(grants))
        LAB["advance_reserved"](job, key(grants), reverse=reverse)
        assert job.settled and not job.remaining
        return job

    # The same q97 opening as listener_native.record, arm A.
    bank = clear(LAB["Settlement"](mesh).advance(), {5: 97})
    early = bank.credit[ix[18]]
    bank = LAB["reserve"](bank, key({9: 1, 18: 1}))
    LAB["advance_reserved"](bank, key({9: 1}), limit=0)
    while bank.credit[ix[18]] == early:
        assert not bank.settled
        bank.advance(limit=1, reverse=reverse)
    LAB["advance_reserved"](bank, key({18: 1}), reverse=reverse)
    bank = clear(bank, {0: 1})
    assert ARM == "3,3,0,0,0"
    base = clear(clear(bank, {5: 3, 12: 3}), {7: 1})
    for label, value in ROW["start"].items():
        i = ix[int(label)]
        assert [base.credit[i], base.debit[i], base.stock[i], base.hand[i]] == value

    if orders is None:
        assert reference is None
        raw = decompress((HERE.parent / "addition.json.gz").read_bytes())
        assert (
            sha256(raw).hexdigest()
            == "9b7017a63574444d4ab90335e85211d15277fc893004cde1c4142e3374bcc1d9"
        )
        reference = {k: v[0] for k, v in json.loads(raw).items()}
        orders = {
            k: p + ((None, 54, 1),) for k, p in EXTRA["orders"](ROW["start"]).items()
        }
    assert orders.keys() == reference.keys()
    start = base.credit + base.debit
    result = {}
    for label, changes in orders.items():
        funds = Counter({int(k): v for k, v in ROW["collar"]["grants"].items()})
        for src, dst, units in changes:
            if src is not None:
                funds[src] -= units
            funds[dst] += units
        assert min(funds.values()) >= 0
        run = LAB["reserve"](base, key(funds))
        LAB["advance_reserved"](run, key(funds), limit=0)
        original = reference[label]["words"]
        rows = {}
        while not run.settled:
            before = {u: int(run.credit[ix[u]]) for u in STOPS}
            run.advance(limit=1, reverse=reverse)
            for u, candidates in STOPS.items():
                i = ix[u]
                credit = int(run.credit[i])
                if credit == before[u] or credit not in candidates:
                    continue
                tag = f"{u}/{credit}"
                assert tag not in rows
                end = int(run.credit[i] + run.debit[i])
                own = bytes.fromhex(original[str(u)])
                pos = end - int(start[i])
                assert run.words(i)[start[i] :].tobytes() == own[:pos]
                past = own[pos:]
                # In an eligible no-grant book the next intake is the
                # consecutive block of receipts after the issues.
                if not past or past[0] % 8 >= 3:
                    continue
                upcoming = []
                for op in past:
                    if op % 8 >= 3:
                        upcoming.append(op % 8)
                    elif upcoming:
                        break
                if not upcoming:
                    continue
                observations = []
                for size in (1, 2, 3, 4):
                    branch = LAB["reserve"](run, key({u: size}))
                    LAB["advance_reserved"](branch, key({u: size}), limit=0)
                    owed = Counter(upcoming)
                    cursor = end
                    while +owed:
                        assert not branch.settled
                        branch.advance(limit=1, reverse=reverse)
                        suffix = branch.words(i)[cursor:]
                        for x in suffix:
                            if x % 8 >= 3:
                                owed[int(x) % 8] -= 1
                        cursor += len(suffix)
                    assert branch.words(i)[:end].tobytes() == run.words(i).tobytes()
                    observations.append(branch.words(i)[end:].tobytes().hex())
                rows[tag] = observations
        baseline = {
            str(u): run.words(ix[u])[start[ix[u]] :].tobytes().hex()
            for u in range(mesh.sink)
            if run.credit[ix[u]] + run.debit[ix[u]] != start[ix[u]]
        }
        assert baseline == original
        result[label] = rows
    print(
        "reverse",
        reverse,
        len(result),
        "purchases",
        sum(map(len, result.values())),
        "cuts",
        flush=True,
    )
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    data = capture(False)
    assert capture(True) == data
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "stops.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(len(raw), sha256(raw).hexdigest())
