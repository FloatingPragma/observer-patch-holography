"""Measure the four held chains of PREDICT.md on fresh copies."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
PLAN = "02c5fe3b1a84821dc2c6e7d0589884a792f5acf7db13264cd51bfcdcb5af0120"


def forecast():
    text = (HERE / "PREDICT.md").read_bytes().partition(b"\n## Results")[0]
    assert sha256(text.rstrip() + b"\n").hexdigest() == PLAN


def capture():
    forecast()
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    profile = run_path(str(HERE / "acquire_profiles.py"))
    chain = run_path(str(HERE / "acquire_843.py"))["payment_chain"]
    R = run_path(str(HERE / "radial.py"))
    sink, links, hand, _, _ = R["read"]()
    _, _, centres, cases = profile["design"](R["G"], links)
    q = profile["funding"](links, centres, cases["north"], False)
    q[1739] -= 1
    q[1574] = q.get(1574, 0) + 1
    result = None
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        for back in (False, True):
            b = Settlement(a)
            b.advance(reverse=back)
            assert b.settled and not len(b.tape)
            b = reserve(b, q)
            advance_reserved(b, q, reverse=back)
            assert b.settled and not b.remaining and all(b.stock[u] == 1 for u in links)
            # Only totals on the held copy. No survey.
            counts = [[int(b.credit[u]), int(b.debit[u])] for u in links]
            held = []
            for _ in range(4):
                start = b.credit + b.debit
                b = reserve(b, {1360: 1})
                advance_reserved(b, {1360: 1}, reverse=back)
                assert b.settled and not b.remaining
                held.append(chain(b, start, 1360))
            trial = [counts, held]
            if result is None:
                result = trial
            assert result == trial
            print(
                rev,
                back,
                [counts[list(links).index(u)][0] for u in (381, 2013, 1122, 1465)],
                list(map(len, held)),
            )
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "prediction.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
