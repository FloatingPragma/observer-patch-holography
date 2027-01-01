"""Work purchases branching from the original 40 starts. No purchase feeds back."""

import ctypes
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SCAN = HERE.parent
LAW = next(p for p in SCAN.parents if p.name == "level_indexed_repair")
BASE = run_path(str(SCAN.parents[1] / "run.py"))
LAB = run_path(str(SCAN / "acquire.py"))
L = run_path(str(HERE / "read.py"))
N = BASE["N"]
M = run_path(
    str(
        LAW
        / "experiments/particle_identification/energy/rest_pair/optical_x/mobile_meter/acquire.py"
    )
)


def price(bank, sites, jobs, buyer=19):
    # A single denial stops the list before writing the denied issue.
    ids = {u: u for u in sites}
    b = M["clone"](bank, ids, space=jobs + 1, roster=ids)
    b.front = np.pad(b.front, ((0, 0), (0, jobs + 1)))
    lab = M["Lab"](b, ids)
    old = b.credit + b.debit
    request = np.full(jobs, buyer, dtype=np.int32)
    rc = lab.engine.mounted(
        ctypes.byref(lab.view),
        b.a.sink,
        b.a.bea,
        b.front.shape[1],
        request.ctypes.data,
        jobs,
    )
    assert rc == 8
    unpaid = jobs - int(b.debit[buyer] - bank.debit[buyer])
    assert 0 < unpaid < jobs
    lab.funds(buyer, unpaid)
    lab.command([buyer] * unpaid)
    assert (
        b.debit[buyer] - bank.debit[buyer] == jobs
        and b.hand[buyer] == bank.hand[buyer]
        and b.stock[buyer] == 1
    )
    return dict(price=unpaid, jobs=lab.pages(old))


def release(row, a, warm, probe, reverse):
    sites = row["sites"]
    jobs = 3 * (warm + 240) + 3
    funds = a.stock.copy()
    funds[sites] = 1
    funds[19] += jobs
    start = replace(a, stock=funds, sources=[19])
    b = N["reserve"](N["Settlement"](start), {23: 83})
    b.advance(limit=1, reverse=reverse)

    def drive(seq):
        for g in seq:
            if g:
                N["advance_reserved"](b, {23: 1}, limit=2, reverse=reverse)
            else:
                b.advance(limit=2, reverse=reverse)
            assert not b.settled

    drive(bytes(warm) + LAB["PROBE"])
    d = L["residue"](L["payments"](b.words(19).tobytes()))
    wait = (-9 * d) % 20
    drive(bytes(wait) + probe)
    first = price(b, sites, jobs)
    drive(LAB["PROBE"])
    assert not b.remaining and b.debit[19] == 3 * (warm + 164 + wait)
    return dict(
        first=first,
        last=price(b, sites, jobs),
        words=[b.words(u).tobytes().hex() for u in sites],
    )


def main():
    data = []
    for rev in (False, True):
        row, a = BASE["reps"](rev)
        for warm in range(64, 104):
            pair = []
            for probe in L["PROBES"]:
                trial = release(row, a, warm, probe, False)
                assert release(row, a, warm, probe, True) == trial
                pair.append(trial)
            data.append(pair)
        print("40 pairs, both traversals, reversed priority", rev, flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    print(sha256(raw).hexdigest(), flush=True)
    file = HERE / "jobs.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(file.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
