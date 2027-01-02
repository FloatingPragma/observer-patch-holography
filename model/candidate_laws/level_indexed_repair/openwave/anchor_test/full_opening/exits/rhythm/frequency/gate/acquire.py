"""Local one-grant gate at 18. Save complete signed books and trigger inputs."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "acquire.py"))
A, LAB = F["A"], F["LAB"]
RETURN = [*range(6, 10), *range(12, 20)]
PLAN = "61a9b2f3ad93d5ce20f160f43df61369006da226787af8e89c3773dd7984fb08"


def trial(parent, job, flip, reverse):
    prep, one, zero, k, delay = job
    b = LAB["reserve"](parent, prep + [1] * one + [0] * zero + RETURN + [26])

    def advance(funds=(), n=-1):
        LAB["advance_reserved"](b, funds, limit=n, reverse=reverse)
        if n == -1:
            assert b.settled and all(b.stock[:38] == 1)

    def clear(funds):
        start = A["cut"](b)
        advance(funds)
        return A["since"](b, start)

    setup = [clear([u]) for u in prep]
    start = A["cut"](b)
    c0, c11 = int(b.credit[0]), int(b.credit[11])
    d18 = int(b.debit[18])
    last = start[18]
    reports = []
    loaded = gate = pulse = None
    advance({1: one}, 0)
    while not b.settled:
        advance((), 1)
        if loaded is None and int(b.credit[0]) >= c0 + 2:
            loaded = int(b.credit[0]) - c0
            advance({0: zero}, 0)
        end = int(b.debit[18] + b.credit[18])
        if end == last:
            continue
        recent = b.words(18)[last:end]
        last = end
        if (253 if flip else 251) not in recent:
            continue
        t = int(b.debit[18]) - d18
        x = int(b.known[18, 1]) - c11
        reports.append([t, x, len(recent)])
        if delay is None or t < 120 + 12 * k:
            continue
        if delay in (1, 7, 13):
            # Covered control. Reports are archived for audit only.
            pulse = 120 + 12 * k
        else:
            y, z = reports[-2][1], reports[-3][1]
            if pulse is None and (x - y == 5 or (y - z, x - y) == (4, 3)):
                pulse = t
        if pulse is not None and t >= pulse + delay:
            gate = A["cut"](b)
            advance([18])
            break
    assert loaded and (gate is None) == (delay is None) and b.settled
    pages = A["since"](b, start)
    finish = clear([u for u in RETURN if u != 18 or gate is None])
    probe = clear([26])
    assert not b.remaining
    return [setup, loaded, reports, gate, pages, finish, probe]


def acquire(blind):
    if blind:
        assert (
            sha256((HERE / "BLIND.md").read_bytes()).hexdigest()
            == "892b87d6a774da9c37d08195f1df5abdc083ac54bb3a2fa5fcf0b4d6218c7dc7"
        )
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    rows = []
    for flip in (False, True):
        parent = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for p, (one, zero), (k, d) in product(
            ([34], [37], [34, 37], [37, 34]),
            ((240, 240), (402, 240), (240, 402)),
            product((0, 3, 9), (1, 7, 13))
            if blind
            else [(0, None), *product((0, 3, 9), (0, 6))],
        ):
            job = [p, one, zero, k, d]
            data = trial(parent, job, flip, False)
            assert trial(parent, job, flip, True) == data
            panel.append([job, data])
        rows.append([flip, A["since"](parent, [0] * 38), panel])
        print("priority", flip, len(panel), flush=True)
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        [],
        ["--record"],
        ["--blind"],
        ["--blind", "--record"],
    ):
        raise SystemExit("Use assertions. --record creates an absent archive.")
    blind = "--blind" in sys.argv
    data = acquire(blind)
    path = HERE / ("blind.json.gz" if blind else "records.json.gz")
    if "--record" in sys.argv:
        with path.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(path.read_bytes())
    print(sha256(data).hexdigest(), len(data))
