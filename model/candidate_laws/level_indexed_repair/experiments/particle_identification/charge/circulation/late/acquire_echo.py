"""Interrogate a collected flight, with a separately selectable late donor."""

from dataclasses import replace
from itertools import product
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from trial import B, ENDS, LEADS, apparatus, physical, measure, source_meter  # noqa: E402

CATCH, LEAD = ENDS
DONORS = [path[0] for path in LEADS[1]]


def prepare(width, priority, late):
    cold, ids, pilots, parked = apparatus(width, priority, 1)
    if late:
        stock, hand = cold.a.stock.copy(), cold.a.hand.copy()
        parked.remove(LEAD)
        u = ids[LEAD]
        assert stock[u] == 1 and cold.a.near[u, hand[u]] == ids[B[0]]
        stock[u] = 0
        hand[u] = (hand[u] + 1) % 3
        cold = physical.Settlement(replace(cold.a, stock=stock, hand=hand)).advance()
    return cold, ids, pilots, parked


def run(width):
    cases, rosters = {}, [{}, {}]
    for priority, late in product(range(2), repeat=2):
        roster = rosters[priority]
        cold, ids, pilots, parked = prepare(width, priority, late)

        def pay(bank, *grants):
            return measure(bank, ids, list(grants), roster)

        for x, y in product(range(2), repeat=2):
            ready, prep = pay(cold, pilots[0][x], pilots[1][y])
            initial = []
            if late:
                ready, admission = pay(ready, B[0])
                initial.append(admission)
                assert ready.credit[ids[CATCH]] == 1
                assert ready.credit[ids[LEAD]] == 0
            blank = source_meter(ready, ids, roster)
            rows = {}
            for donor in DONORS:
                endpoint, launch = pay(ready, donor)
                assert endpoint.credit[ids[CATCH]] == 1
                assay = source_meter(endpoint, ids, roster)
                _, burst = pay(endpoint, *([CATCH] * 46))
                probes = []
                bank = endpoint
                for _ in range(46):
                    bank, step = pay(bank, CATCH)
                    probes.append(step["books"])
                rows[donor] = dict(
                    launch=launch, assay=assay, burst=burst["books"], probes=probes
                )
            key = f"{priority}/{x}/{y}/{late}"
            cases[key] = dict(
                parked=parked, prep=prep, initial=initial, blank=blank, rows=rows
            )
        print(width, priority, late, "complete", flush=True)
    return dict(cases=cases, rosters=rosters)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. Optional --record to create a missing archive."
        )
    archive = run(9)
    assert archive == run(13)
    data = json.dumps(archive, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "returns.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as target:
            target.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print("All 48 releases and both grant schedules match on both collars.")
