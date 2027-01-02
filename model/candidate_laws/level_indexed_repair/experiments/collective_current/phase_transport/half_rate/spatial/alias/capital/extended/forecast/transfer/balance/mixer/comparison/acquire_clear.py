"""Use the reference reservation API to clear both three-grant schedules."""

from concurrent.futures import ProcessPoolExecutor
from gzip import compress, decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
PLAN = "431e17c23d9a8fb7de4268450821d424cb0f9f1c99dc787443800d7ff210f115"
FILE = HERE / "clear.json.gz"


def extended_chart(src):
    import numpy as np
    from inspect import getfile, unwrap

    acq = src["SP"]["ACQ"]
    mirror = run_path(getfile(unwrap(acq["TEMPLATE"])))
    radius = 150
    distance = mirror["reader"]["region"]["region"](32590, radius)
    a = mirror["window"](radius)
    index = {h: i for i, h in enumerate(a.names)}
    assert set(index) == set(distance) | {0, 3}
    depth = np.repeat([distance.get(h, -1) for h in a.names], 2)
    acq["TEMPLATE"] = lambda level, reverse: (a, index)

    def guard(bank):
        assert bank.a.names == a.names
        spent = bank.sent[:-1].sum(axis=1) > 0
        assert min(depth[spent]) >= 0 and max(depth[spent]) < radius
        return int(max(depth[spent]))

    return guard


def run(task):
    from inspect import getfile

    (n, s, key, _, marks), full, *extension = task
    starts = range(7, 19) if extension else range(1, len(marks) + 1)
    src = run_path(str(LAB["A"]["A"]["LAB"]["LAB"] / "acquire.py"))
    guard = extended_chart(src) if full else None
    _, _, rings, chart, addresses = LAB["Q"]["LAB"]["layout"](n)
    parent, nodes, early = src["prepare"](
        n, bool(s), chart, addresses, rings, key, src["SP"]["RIG"]["TABLE"]
    )
    folder = Path(getfile(type(parent))).parent
    sys.path.insert(0, str(folder))
    try:
        library = run_path(str(folder / "continuation.py"))
    finally:
        sys.path.pop(0)
    launch = parent.credit + parent.debit
    x, b, c, _, _, _, payer = LAB["sites"](rings, chart)
    targets = [nodes[v] for v in (x, b, c)]
    result = []
    for k in starts:
        for late in (0, 1):
            copy = library["reserve"](parent, targets)

            def word(v):
                j = nodes[v]
                return copy.words(j)[launch[j] :].tobytes()

            funded = {}
            while copy.remaining:
                assert not copy.settled
                copy.advance(limit=1, reverse=bool(s))
                for v in (x, b, c):
                    if nodes[v] not in copy.remaining:
                        continue
                    page = word(v)
                    incoming = [flag for flag, _ in groupby(page, lambda t: t % 8 >= 3)]
                    if v == x:
                        due = sum(incoming) == 2 * k - 1 + late
                    elif v == b:
                        slot = chart[b][1].index(payer) + 3
                        due = sum(op % 8 == slot for op in page) == k
                    else:
                        due = sum(incoming) == 2 * k + 3 and not incoming[-1]
                    if due:
                        funded[v] = len(page)
                        library["advance_reserved"](copy, [nodes[v]], limit=0)
            # This verifies every final balance, next door and directed total
            # against the independent clearing queue with all three grants.
            copy.advance(reverse=bool(s))
            assert copy.settled
            result.append([k, late, funded, {v: word(v).hex() for v in nodes}])
            if full:
                result[-1].append(guard(copy))
    return [n, s, key, early, result]


def main():
    late = "--late" in sys.argv
    full = "--full" in sys.argv or late
    if full:
        assert (
            sha256((HERE / "FULL_PLAN.md").read_bytes()).hexdigest()
            == "b130e9f9f25c7164c54a8d889f078c9d2ce838f349c153ef40ae761d93340b02"
        )
    assert sha256((HERE / "CLEAR_PLAN.md").read_bytes()).hexdigest() == PLAN
    archive = HERE / "full.json.gz" if full else FILE
    rows = [r for r in LAB["M"]["openings"]() if r[0] == 202 and r[2][1] == "b"]
    assert len(rows) == 8
    tasks = [(r, full) for r in rows]
    if late:
        assert (
            sha256((HERE / "LATE_PLAN.md").read_bytes()).hexdigest()
            == "ec8d655a9a85f4e28aec8430d9c7f0e76a7d30b7931fba173b0ef8fd7e25a19f"
        )
        archive = HERE / "late.json.gz"
        tasks = [(r, True, "late") for r in rows if not r[1]]
    with ProcessPoolExecutor(max_workers=4) as pool:
        data = list(pool.map(run, tasks))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with archive.open("xb") as f:
            f.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(
        sum(len(row[-1]) for row in data),
        "cleared comparisons",
        sha256(raw).hexdigest(),
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--late"],
        ["--late", "--record"],
        ["--full"],
        ["--full", "--record"],
    ):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    main()
