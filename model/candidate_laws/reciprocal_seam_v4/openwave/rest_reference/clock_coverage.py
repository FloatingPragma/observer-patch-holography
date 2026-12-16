"""Which of the nine eight-seat experiments could receive a new question?"""

from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
from math import comb
from hashlib import file_digest, sha256
import json
from pathlib import Path

import numpy as np

from ....reciprocal_seam.runs.read_selected import packed_blocks
from ..slice202 import window

OUT = Path(__file__).with_suffix(".json")
GUIDE = OUT.with_name("spatial_inputs.json")
PIN = "c5cac7adfa7a6ebf40bd93771d8e5eec90f2eac4f665a4f5fce71a779034c44e"


def guides():
    raw = GUIDE.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    return {
        (s["group"], s["entry"]): s["path"][-8:] for s in json.loads(raw)["sources"]
    }


def read_archive(root):
    panel = window.load("ranges.json")
    manifest = (root / "level202-r13952/manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == window.PINS[window.RUN + "manifest.json"]
    folder = root / "journals"
    raw = (folder / "histories.json").read_bytes()
    assert sha256(raw).hexdigest() == panel["histories_sha256"]
    files = {h["receiver"]: h for h in json.loads(raw)["records"]}
    seats = sorted({k for path in guides().values() for k in path})
    reports = {k: [] for k in seats}
    for owner, horizon in zip(panel["offsets"], panel["productive_ticks"], strict=True):
        meta = files[owner]
        assert horizon == meta["productive_ticks"]
        path = folder / f"{owner}.npz"
        with path.open("rb") as stream:
            assert file_digest(stream, "sha256").hexdigest() == meta["journal_sha256"]
        hits = {}
        for keys, t, c in packed_blocks(path, meta["origins"]):
            lo, hi = int(keys[0]), int(keys[-1])
            for k in seats:
                if lo <= k <= hi:
                    j = keys.searchsorted(np.uint64(k))
                    if keys[j] == k:
                        hits[k] = [int(t[j]), *divmod(int(c[j]), 4)]
            if hi >= seats[-1]:
                break
        for k in seats:
            reports[k].append(hits.get(k))
    return dict(
        manifest=sha256(manifest).hexdigest(),
        journal_index=panel["histories_sha256"],
        guides=PIN,
        observers=panel["offsets"],
        horizons=panel["productive_ticks"],
        columns=["local_receipt", "ingress", "initial_load"],
        reports={str(k): v for k, v in reports.items()},
    )


def joined(data):
    panel = window.load("ranges.json")
    assert data["manifest"] == window.PINS[window.RUN + "manifest.json"]
    assert data["journal_index"] == panel["histories_sha256"] and data["guides"] == PIN
    assert (
        data["observers"] == panel["offsets"]
        and data["horizons"] == panel["productive_ticks"]
    )
    reports = data["reports"]
    assert set(reports) == {str(s) for path in guides().values() for s in path}
    for row in reports.values():
        assert len({r[2] for r in row if r}) == 1
        for j, (r, h) in enumerate(zip(row, data["horizons"], strict=True)):
            if r is None:
                continue
            assert 0 < r[0] <= h and 0 <= r[1] < 3 and 0 <= r[2] < 3
            for i, x in enumerate(row):
                bound = r[0] + panel["direct_records"][j][i]
                assert (x is None and bound > data["horizons"][i]) or (
                    x is not None and x[0] <= bound
                )
    out = []
    for (group, entry), seats in guides().items():
        rows = [reports[str(k)] for k in seats]
        last = [
            max(v[0] for v in peers) if all(peers) else None
            for peers in zip(*rows, strict=True)
        ]
        assert last[0] is not None
        loads = [v[0][2] for v in rows]
        # Initial sharp loads have not been filtered for a specific occupancy.
        out.append(
            dict(
                group=group,
                entry=entry,
                initial=loads,
                last=last,
                centre_all_budget=data["horizons"][0] - 3 * last[0],
            )
        )
    return out


def endpoint_deadlines(data):
    seats = guides()[5, 21352]
    h = data["horizons"]
    start = 2 * max(data["reports"][str(k)][0][0] for k in seats)
    deadlines = [
        limit - r[0] for limit, r in zip(h, data["reports"][str(seats[7])], strict=True)
    ]
    return dict(
        first_common=start,
        latest_answer=deadlines,
        copies_centre=(deadlines[0] - start) // 3,
        copies_everyone=(min(deadlines) - start) // 3,
        copies_prearranged=min(deadlines) // 3,
    )


def rates():
    with OUT.with_name("mass_table.csv").open() as stream:
        rows = {
            r["pattern"]: r
            for r in csv.DictReader(stream)
            if r["group"] == "5" and r["entry"] == "21352" and r["f"] == "-1"
        }
    for row in rows.values():
        assert [int(row[f"holder_{i}"]) for i in range(8)] == guides()[5, 21352]
        assert row["manifest_sha256"] == window.PINS[window.RUN + "manifest.json"]
    return rows["balanced"], rows["insert"]


def cost_cap(a, b):
    eps = Q(1, 10**8)
    lo, hi = min(a, b) - eps, max(a, b) + eps
    assert 0 < lo <= hi < 1
    return (hi - lo) ** 2 * (1 / lo + 1 / (1 - hi)) / 4


def low_tail(num):
    return Q(
        sum(comb(1600, i) * num**i * (100000 - num) ** (1600 - i) for i in range(199)),
        100000**1600,
    )


def power():
    a, b = rates()
    middle = max(
        cost_cap(Q(a[f"return_{j}"]), Q(b[f"return_{j}"])) / j for j in range(1, 7)
    )
    high, low = Q(a["right_return_3"]), Q(b["right_return_3"])
    assert high - Q(1, 10**8) > Q(14028, 100000) and low + Q(1, 10**8) < Q(
        10886, 100000
    )

    def up(x):
        return -(-x * 10**12 // 1)

    return dict(
        middle_cost_per_write=up(middle),
        endpoint_cost_per_three=up(cost_cap(high, low)),
        miss_balanced=up(low_tail(14028)),
        miss_insert=up(1 - low_tail(10886)),
    )


def summarize(data):
    return dict(
        paths=joined(data), endpoint=endpoint_deadlines(data), ceilings_1e12=power()
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument(
        "--archive",
        type=Path,
        help="Mounted observations folder, otherwise use the small checked extract",
    )
    p = cli.parse_args()
    data = read_archive(p.archive) if p.archive else json.loads(OUT.read_bytes())
    data["comparison"] = summarize(data)
    print(json.dumps(data, separators=(",", ":")))
