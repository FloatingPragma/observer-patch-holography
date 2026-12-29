"""Restore the ring after a classified science shot and cash the exterior receipts."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SHOT = run_path(str(HERE.parent / "acquire.py"))
READ = run_path(str(HERE.parent / "read.py"))
P = run_path(str(HERE.parents[1] / "calibration" / "protocol.py"))
M, F, LAW, SITES = (SHOT[k] for k in ("M", "F", "S", "SITES"))
PROBE = M["prior"]["PROBE"]


def acquire(width):
    mesh, ids, _ = M["prior"]["LAB"]["apparatus"](width)
    names = {j: u for u, j in ids.items()}
    neighbours = {}
    sites = [ids[u] for u in SITES]
    enrolled = ((), *((s,) for s in range(6)), *F["PAIRS"])
    route = P["R"]["corrections"](P["TARGET"])
    rows = []
    collectors = sorted(
        {v for u in SITES[12:] for v in LAW.chart(u) if LAW.drain(v // 2)}
    )
    assert collectors == [33358365]
    for u in SITES[12:]:
        for v, j in zip(LAW.chart(u), mesh.near[ids[u]], strict=True):
            assert (j == mesh.sink) == LAW.drain(v // 2)

    def fixed_jobs(bank):
        # Fifteen issues per home. Admit one additional grant only after refusal.
        fork = LAW.reserve(bank, {j: 16 for j in sites[12:]})
        before = PROBE["counts"](fork)
        cash = int(fork.stock[mesh.sink])
        panels = []
        for j in sites[12:]:
            turns = []
            while turns.count(0) < 15:
                st = int(PROBE["mounted"](fork, [j]))
                assert st in (0, 8)
                turns.append(st)
                if st == 8:
                    LAW.advance_reserved(fork, [j], limit=0)
            panels.append(turns)
        return {
            "turns": panels,
            "words": PROBE["delta"](fork, before),
            "collector": int(fork.stock[mesh.sink]) - cash,
        }

    def funds(bank):
        total = Counter()
        for (j, _), values in bank.funding_log.items():
            total[j] += sum(values)
        return [sum(total[j] for j in block) for block in (sites[:6], sites[6:12])]

    def redeem(bank):
        # Each counterfactual offer admits no grants and keeps every other payer parked.
        assays = []
        for u in SITES[12:]:
            fork = LAW.reserve(bank, [])
            before = PROBE["counts"](fork)
            statuses = []
            while not statuses or statuses[-1] == 0:
                st = int(PROBE["mounted"](fork, [ids[u]]))
                assert st in (0, 8)
                statuses.append(st)
            words = PROBE["delta"](fork, before)
            for v in words:
                key = int(v)
                neighbours[v] = [
                    list(LAW.chart(key)),
                    [names.get(j) for j in mesh.priority[ids[key]]],
                ]
            assays.append({"turns": statuses, "words": words})
        return assays

    def pay_together(bank, assays):
        fork = LAW.reserve(bank, [])
        before = PROBE["counts"](fork)
        for u, assay in zip(SITES[12:], assays, strict=True):
            for _ in range(assay["turns"].count(0)):
                assert int(PROBE["mounted"](fork, [ids[u]])) == 0
        return PROBE["delta"](fork, before)

    baseline = None
    for pair, omit in [*((p, False) for p in enrolled), ((0, 1), True)]:
        bank, meter = M["make_meter"](mesh, ids, F["TARGET"], 34, SHOT["rim_opening"]())
        commission = meter(range(6))
        if baseline is None:
            baseline = redeem(bank)
            standard = fixed_jobs(bank)
        before = funds(bank)
        shot = SHOT["take_shot"](bank, ids, pair)
        after_shot = funds(bank)
        arity = 12 - sum(READ["reading"](shot)[1])
        source = READ["classify"](shot) if arity == 2 else pair
        assert source is not None and len(source) == arity
        _, post = F["predict"](P["TARGET"], source)
        correction = () if omit else route[post]
        restored = [meter((s,)) for s in correction]
        after_return = funds(bank)
        jobs = redeem(bank)
        joint = pay_together(bank, jobs)
        basket = fixed_jobs(bank)
        check = [meter((s,)) for s in P["CONFIRM"]]
        after_check = funds(bank)
        snapshots = [before, after_shot, after_return, after_check]
        funding = [
            [z - a for a, z in zip(x, y, strict=True)]
            for x, y in zip(snapshots[:-1], snapshots[1:], strict=True)
        ]
        rows.append(
            dict(
                pair=pair,
                omit=omit,
                shot=shot,
                correction=correction,
                restore=restored,
                jobs=jobs,
                joint=joint,
                basket=basket,
                confirmation=check,
                funding=funding,
            )
        )
    return {
        "commission": commission,
        "chart": neighbours,
        "collectors": collectors,
        "standard": standard,
        "baseline": baseline,
        "rows": rows,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")

    def pack(w):
        return json.dumps(acquire(w), sort_keys=True, separators=(",", ":")).encode()

    raw = pack(4)
    assert pack(6) == raw
    dest = HERE / "books.json.gz"
    if sys.argv[1:] and not dest.exists():
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("29 continuations and all exterior job assays match on both collars.")
