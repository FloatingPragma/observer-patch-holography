"""Late preparation and a local test on the settled reference law."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "acquire.py"))
A, LAB = F["A"], F["LAB"]
PLAN = "a6694532ee8d66c6502ad6cc48e628e212267947a14cc77191862c7a8379d523"


def trial(base, case, flip, reverse, blind=False):
    pulse_end = 134
    if len(case) == 4:
        date_a, date_b, k, one = case
        zero = 300 if blind else one
        n = 2
        pulse_end = 360 if blind else 158
        dates = {u: d for u, d in ((34, date_a), (37, date_b)) if d}
        donors = list(dates)
    elif len(case) == 5:
        donor, n, k, one, zero = case
        donors, date = [donor], 51
    else:
        donors, date, k = case
        n, one, zero = 2, 240, 240
    if len(case) != 4:
        dates = dict.fromkeys(donors, date)
    tail = list(range(32, 38)) * 2
    b = LAB["reserve"](base, [1] * one + [0] * zero + [*donors, 26] + tail)

    def pay(batch=(), limit=-1):
        LAB["advance_reserved"](b, batch, limit=limit, reverse=reverse)
        if limit < 0:
            assert b.settled and all(b.stock[:38] == 1)

    def clear(batch):
        cut = A["cut"](b)
        pay(batch)
        return A["since"](b, cut)

    start = A["cut"](b)
    prev = {v: start[v] for v in (18, 32)}
    intakes = []
    reports = []
    grants = {0: 2, **{u: d + 6 * k for u, d in dates.items()}, 32: 54 + 6 * k}
    cuts = {}

    def receipts(u):
        return int(b.credit[u] - base.credit[u])

    pay({1: one}, 0)
    while not b.settled:
        pay((), 1)
        for v in (18, 32):
            end = int(b.credit[v] + b.debit[v])
            if prev[v] == end:
                continue
            words = b.words(v)[prev[v] : end].tolist()
            prev[v] = end
            if v == 18:
                if (253 if flip else 251) in words:
                    reports.append(
                        [
                            int(b.debit[v] - base.debit[v]),
                            int(b.known[v, 1]) - int(base.credit[11]),
                        ]
                    )
            elif words[0] >= 251:
                # Payers have no intake on the same visit.
                sources = (25, 21) if flip else (21, 25)
                incoming = [b.known[sources[x - 251]].tolist() for x in words]
                intakes.append([end - start[v], incoming, b.known[v].tolist()])
        for u, threshold in grants.items():
            if str(u) not in cuts and receipts(u) >= threshold:
                cuts[str(u)] = [receipts(u), A["cut"](b)]
                units = {0: zero, 32: n}.get(u, 1)
                if units:
                    pay({u: units}, 0)
        if (
            len(cuts) == len(grants)
            and int(b.debit[18] - base.debit[18]) >= pulse_end + 12 * k
            and prev[32] - start[32] >= 122 + 12 * k
        ):
            pay()
            break
    assert len(cuts) == len(grants) and reports and intakes
    pages = A["since"](b, start)
    for _ in range(n):
        tail.remove(32)
    restored = clear(tail)
    probe = clear([26])
    assert not b.remaining
    return [cuts, intakes, reports, pages, restored, probe]


def acquire(control, both, blind):
    if blind:
        assert (
            sha256((HERE / "START.md").read_bytes()).hexdigest()
            == "9d3a994ce45e38ab385b178cd08c7c11fc7e5f0a0e127163209d9d5086c50705"
        )
    if both:
        assert (
            sha256((HERE / "BOTH.md").read_bytes()).hexdigest()
            == "9adc4b3f95399df9f7aeda1b79448cdd4cb063b2e38a113ba14680cf4f1d050c"
        )
    if control:
        assert (
            sha256((HERE / "CONTROL.md").read_bytes()).hexdigest()
            == "c0407c9cb253371a4ab8a40ba0a50a6c592f7cf6163d32e42f4946cf517ed65f"
        )
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    groups = []
    for flip in (False, True):
        base = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        jobs = (
            [u, n, k, one, zero]
            for u, n, k, (one, zero) in product(
                (34, 37), range(3), (0, 1, 7, 18), ((240, 240), (402, 240), (240, 402))
            )
        )
        if control:
            jobs = (
                [donors, d, k]
                for k in (0, 3, 18)
                for donors in ([], [34], [37], [34, 37])
                for d in (range(51, 56) if donors else [51])
            )
        if both:
            dates = [0, 51, 52, 53, 54, 55]
            jobs = (list(case) for case in product(dates, dates, (2, 11), (246, 402)))
        if blind:
            dates = [0, 12, 35, 68, 85]
            jobs = (list(case) for case in product(dates, dates, (0,), (300, 462)))
        for job in jobs:
            result = trial(base, job, flip, False, blind)
            assert result == trial(base, job, flip, True, blind)
            panel.append([job, result])
        print(flip, len(panel), flush=True)
        groups.append(
            [flip, A["since"](base, [0] * 38), base.known[:38].tolist(), panel]
        )
    return json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    import argparse

    parser = argparse.ArgumentParser()
    group = parser.add_mutually_exclusive_group()
    for panel in ("control", "both", "start"):
        group.add_argument("--" + panel, action="store_true")
    parser.add_argument(
        "--record", action="store_true", help="Create an absent archive."
    )
    options = parser.parse_args()
    data = acquire(options.control, options.both, options.start)
    suffix = next(
        (name for name in ("control", "both", "start") if getattr(options, name)),
        "records",
    )
    path = HERE / (suffix + ".json.gz")
    if options.record:
        with path.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(path.read_bytes())
    print(sha256(data).hexdigest(), len(data))
