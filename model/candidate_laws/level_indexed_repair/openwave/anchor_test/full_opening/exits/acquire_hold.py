"""Renew four resting preparations, a free interruption, missing bids and a common test pulse."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
PLAN = "77b1202917ee09f640704bc457a5b3629cfea48e89932716ff724d517be14a17"


def arms(a, b):
    for before in ((), (a,), (b,), (a, b)):
        yield before, ()
        if len(before) < 2:
            yield before, tuple(u for u in (a, b) if u not in before)


def menu():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "1f32a134cbab56b08a31f6814c42668f664b4c7ea60397ad3d3b2e3d5a5d446f"
    )
    for flip, seed, _, tests in json.loads(raw):
        if flip:
            continue
        for a, b, records in tests:
            runs = dict(zip(sorted(set(LAB["programs"](a, b))), records, strict=True))
            for w in LAB["SITES"]:
                hold = runs[((w,),)][0]
                if len(hold) > 1 and str(a) not in hold and str(b) not in hold:
                    yield seed, a, b, w


def record(task):
    seed, a, b, w = task
    lib = run_path(str(HERE.parent / "acquire.py"))
    cold = lib["Settlement"](
        lib["prepare"](0, placement=1, seed=seed, stock=4)
    ).advance()
    data = []
    for before, bid in arms(a, b):
        prefix = (*before, w, *bid)
        responses = []
        fixed = None
        for probe in LAB["SITES"]:
            bank = lib["reserve"](cold, (*prefix, probe))
            snapshots = []
            for u in (*prefix, probe):
                cut = bank.debit + bank.credit
                lib["advance_reserved"](bank, [u])
                assert bank.settled
                snapshots.append(
                    {
                        j: bank.words(j)[cut[j] :].tobytes().hex()
                        for j in LAB["SITES"]
                        if bank.debit[j] + bank.credit[j] > cut[j]
                    }
                )
            responses.append(snapshots.pop())
            if fixed is None:
                fixed = snapshots
            assert fixed == snapshots
        data.append([fixed, responses])
    return [task, data]


def main():
    assert sha256((HERE / "HOLD_PLAN.md").read_bytes()).hexdigest() == PLAN
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(record, menu()))
    raw = json.dumps(results, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "hold.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(len(results), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    main()
