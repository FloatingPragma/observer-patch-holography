"""Acquire the extension of the single-source paths in CREDIT_BALLS.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def capture():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    match = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    links, books, _ = run_path(str(HERE / "radial.py"))["pair_data"]()
    sink, header, _, _ = json.loads(
        decompress((HERE / "two_wells.json.gz").read_bytes())
    )
    paid = books[1]
    previous = dict(
        json.loads(decompress((HERE / "receiver_843.json.gz").read_bytes()))
    )[2124]
    assert len(previous) == 23
    result = None
    for reverse in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=reverse)
        assert a.sink == sink and all(
            list(a.near[u]) == [x, y, z] and a.hand[u] == h for u, x, y, z, h in header
        )
        for back in (False, True):
            clean = Settlement(a).advance(reverse=back)
            assert clean.settled and not len(clean.tape)
            b = reserve(clean, {2124: 8192, 843: 250})
            advance_reserved(b, {2124: 8192}, reverse=back)
            assert b.settled and all(
                list(b.sent[u]) == paid[u][:3]
                and b.credit[u] == sum(paid[u][3:])
                and b.stock[u] == 1
                for u in links
            )
            paths = []
            for _ in range(250):
                last = b.credit + b.debit
                advance_reserved(b, {843: 1}, reverse=back)
                assert b.settled
                paths.append(match(b, last))
            assert not b.remaining and paths[:23] == previous
            if result is None:
                result = paths
            assert paths == result
            print(
                "Reverse intake and traversal",
                reverse,
                back,
                "payments",
                sum(map(len, paths)),
                flush=True,
            )
    return result[23:]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Recording creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    path = HERE / "credit_balls.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(path.name, len(raw), sha256(raw).hexdigest())
