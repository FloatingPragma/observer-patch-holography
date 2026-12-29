"""Repeat every registered source slot, including physical minimum-cost controls."""

from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))["RIG"]
PLAN = "3eba5c35ce03976ef43daed3243df91937f51d9f8ab458f3c8f24d013d87a13e"


def run(width, reporter=None):
    from continuation import reserve, advance_reserved
    from engine import Settlement

    ref = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))[
        "collars"
    ][str(width)]
    mesh, loc, _ = RIG["opening"](0, 1, width)
    hubs, groups = ref["hubs"], ref["targets"]
    targets = sum(groups, [])
    roster = {}

    def give(b, grants):
        homes = [loc(h) for h in grants]
        c = reserve(b, homes)
        advance_reserved(c, homes)
        assert c.settled
        return c

    primed = give(Settlement(mesh).advance(), hubs)
    assert not primed.debit.sum() and not primed.credit.sum()

    def words(b, start):
        stamps = b.credit + b.debit
        prev = start.credit + start.debit
        result = {}
        for k in np.flatnonzero(stamps != prev):
            assert k < mesh.sink
            h = int(2 * mesh.names[k // 2] + int(k % 2))

            def label(i):
                return (
                    None
                    if i < 0 or i == mesh.sink
                    else int(2 * mesh.names[i // 2] + int(i % 2))
                )

            roster[str(h)] = {
                "doors": [label(i) for i in mesh.near[k]],
                "incoming": [label(i) for i in mesh.priority[k]],
            }
            result[str(h)] = b.words(k)[int(prev[k]) :].tobytes().hex()
        return result

    def same(b, c):
        return all(
            np.array_equal(getattr(b, k), getattr(c, k))
            for k in ("stock", "hand", "mask")
        )

    direct = give(primed, targets)
    standard = give(direct, hubs)

    def test(bits):
        grants = []
        for paid, hub, sites in zip(bits, hubs, groups):
            grants += [hub] * 3 if paid else sites
        before = give(primed, grants)
        assert same(before, direct)
        after = give(before, hubs)
        assert same(after, standard)
        if reporter is not None:
            reporter(bits, before, after, groups, hubs, loc, words)
        return {
            "pre": words(before, primed),
            "probe": words(after, before),
            "loss": int(after.stock[-1] - primed.stock[-1]),
        }

    rows = {}
    blocks = []
    for x in range(5):
        slots = []
        for bits, n in zip(((0, 0), (0, 1), (1, 0), (1, 1)), (x, 4 - x, 4 - x, x)):
            key = "".join(map(str, bits))
            for _ in range(n):
                rec = test(bits)
                assert rows.setdefault(key, rec) == rec
                slots.append(key)
        blocks.append(slots)
    controls = {}
    blank = give(primed, hubs)
    for missing in (None, *targets):
        bid = [h for h in targets if h != missing]
        late = give(blank, bid)
        controls["full" if missing is None else str(missing)] = {
            "late": words(late, blank),
            "same": same(late, standard),
            "loss": int(late.stock[-1] - primed.stock[-1]),
        }
    isolated = []
    for j in range(2):
        paid = give(primed, [hubs[j]] * 3)
        assert words(paid, primed) == ref["rows"][f"paid/{j}"]["source"]
        isolated.append(words(paid, primed))
    return dict(
        hubs=hubs,
        groups=groups,
        rosters=roster,
        blocks=blocks,
        cases=rows,
        blank=words(blank, primed),
        controls=controls,
        isolated=isolated,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable checks. --record creates a missing archive.")
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    obj = {str(w): run(w) for w in (1, 2)}
    data = json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(file.read_bytes()) == data
    print(
        "80 enrolled fresh loads and both probe pulses reproduced; seven late bids per collar."
    )
