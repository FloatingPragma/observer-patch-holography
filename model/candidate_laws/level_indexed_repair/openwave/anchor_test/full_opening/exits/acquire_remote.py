"""Fixed remote witness. Retain the signed opening and all single-bid competitors."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "acquire.py"))
PLAN = "bf2f95212a641ba2d683e8bf26f66bf267004b630c5cb92a900ba28f6e943fa0"
SEEDS = (4, *range(128, 384))
W = 16


def pairs(seed, doors, hand):
    for a, b in L["pairs"](doors, hand):
        if seed == 4 and (a, b) != (34, 36):
            continue
        if not set((16, 17)).intersection({a, b, *doors[a], *doors[b]}):
            yield a, b


def menus(pairs):
    return sorted(
        {()} | {(v,) for v in range(38)} | {(x, y) for p in pairs for x in p for y in p}
    )


def record(seed, *, probes=range(38), listeners=(16, 17)):
    lib = run_path(str(HERE.parent / "acquire.py"))
    start = lib["prepare"](0, placement=1, seed=seed, stock=4)
    cold = lib["Settlement"](start).advance()

    def delta(bank, cut):
        return {
            j: bank.words(j)[cut[j] :].tobytes().hex()
            for j in range(38)
            if bank.debit[j] + bank.credit[j] > cut[j]
        }

    plain = delta(cold, [0] * 38)
    doors = [[min(38, int(v)) for v in start.near[u]] for u in range(38)]
    cases = [
        (a, b)
        for a, b in pairs(seed, doors, cold.hand)
        if set(listeners).isdisjoint({a, b, *doors[a], *doors[b]})
    ]
    records = []
    if cases:
        for prep in menus(cases):
            prefix = None
            tests = []
            for probe in probes:
                bank = lib["reserve"](cold, (*prep, probe))
                snapshots = []
                for u in (*prep, probe):
                    cut = bank.debit + bank.credit
                    lib["advance_reserved"](bank, [u])
                    assert bank.settled
                    snapshots.append(delta(bank, cut))
                tests.append(snapshots.pop())
                if prefix is None:
                    prefix = snapshots
                assert prefix == snapshots
            records.append([prep, prefix, tests])
    return [seed, plain, cases, records]


def main():
    assert sha256((HERE / "REMOTE_PLAN.md").read_bytes()).hexdigest() == PLAN
    with ProcessPoolExecutor(max_workers=4) as pool:
        data = list(pool.map(record, SEEDS, chunksize=4))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "remote.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest(), len(raw))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    main()
