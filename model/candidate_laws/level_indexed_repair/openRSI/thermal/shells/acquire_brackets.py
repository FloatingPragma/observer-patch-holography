"""Repeat pulse 23 with signed local windows and controls for BRACKETS.md."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
OBS = (1122, 1608, 1229)


def acquire():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    R = run_path(str(HERE / "receiver_843.py"))
    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    raw = decompress((HERE / "receiver_843.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    sink, links, hand, _, _ = R["R"]["read"]()
    results = []
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        assert all(list(a.priority[v]) == sorted(links[v], reverse=rev) for v in OBS)
        for back in (False, True):
            clean = Settlement(a)
            clean.advance(reverse=back)
            assert clean.settled and not len(clean.tape)
            trials = []
            for donor, paths in json.loads(raw):
                b = reserve(clean, {donor: 8192, 843: 23})
                advance_reserved(b, {donor: 8192}, reverse=back)
                assert b.settled
                for i, path in enumerate(paths, 1):
                    start = b.credit + b.debit
                    if i == 23:
                        retained = {u: b.page[u].copy() for u in OBS}
                        assert all(b.mask[u] == 31 for u in OBS)
                    advance_reserved(b, {843: 1}, reverse=back)
                    assert b.settled and chain(b, start) == path
                assert i == 23 and not b.remaining
                assert all((retained[u] == b.page[u]).all() for u in OBS)
                trials.append(
                    [
                        donor,
                        [
                            [
                                u,
                                int(start[u]),
                                b.words(u)[start[u] - 8 :].tobytes().hex(),
                            ]
                            for u in OBS
                        ],
                    ]
                )
            if back:
                assert results[-1] == [rev, trials]
            else:
                results.append([rev, trials])
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "brackets.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
