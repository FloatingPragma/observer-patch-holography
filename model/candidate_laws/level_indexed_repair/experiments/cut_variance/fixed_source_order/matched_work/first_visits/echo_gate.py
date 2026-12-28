"""Run only the preselected equal-stock/different-hand echo on the native service."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path.insert(0, str(CUT))
from fixed_source_order.measure import (  # noqa: E402
    Settlement,
    advance_reserved,
    np,
    paid_words,
    prepare,
    query,
    replace,
    reserve,
    settle,
)


def acquire(holder, seed):
    historical = json.loads(
        gzip.decompress((CUT / "fixed_source_order/books.json.gz").read_bytes())
    )[seed]
    setup = prepare(202, seed=int(seed), stock=4, reverse_priority=True)
    cold = Settlement(replace(setup, mask=setup.mask & np.uint8(3))).advance()
    common = settle(cold, [0, 2])
    records = {}
    for first, second in ((4, 6), (6, 4)):
        source = reserve(common, [first, second])
        advance_reserved(source, [first], limit=1)
        while source.credit[1] == common.credit[1]:
            assert not source.settled
            advance_reserved(source, limit=1)
        advance_reserved(source, [second], limit=0)
        old = historical["arms"][str(first)]
        assert paid_words(common, source) == old["atAdmission"]
        while not (
            source.stock[holder] == 2 and source.stock[-1] == common.stock[-1] + 1
        ):
            assert not source.settled
            advance_reserved(source, limit=1)
        assert (source.stock[source.a.active] > 1).sum() == 1
        prefix = paid_words(common, source)
        assert all(old["source"][h].startswith(w) for h, w in prefix.items())
        records[first] = dict(
            source=prefix, echoes={d: query(source, d) for d in (0, 3)}
        )
    return dict(holder=holder, seed=seed, arms=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    holder, seed = json.loads((HERE / "readings.json").read_bytes())[
        "firstContrastingHolder"
    ]
    result = json.dumps(
        acquire(holder, seed), separators=(",", ":"), sort_keys=True
    ).encode()
    archive = HERE / "echo-books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(result, mtime=0))
    else:
        assert gzip.decompress(archive.read_bytes()) == result
