"""Take two door reports and a boundary survey per preparation. See MOMENTS.md."""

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

    R = run_path(str(HERE / "radial.py"))
    plan = run_path(str(HERE / "acquire_profiles.py"))
    sink, links, hand, _, _ = R["read"]()
    _, _, centres, cases = plan["design"](R["G"], links)
    inner = centres | {v for u in centres for v in links[u]}
    rim = {v for u in inner for v in links[u]} - inner
    audit = dict.fromkeys(sorted(inner), 1)
    cases["inside"] = cases["north"]

    def first(words):
        return next(k for k in (words & 7).tolist() if k < 3)

    results = []
    for rev in (False, True):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        assert all(list(a.priority[v]) == sorted(links[v], reverse=rev) for v in rim)
        for back in (False, True):
            clean = Settlement(a)
            clean.advance(reverse=back)
            assert clean.settled and not len(clean.tape)
            rows = {}
            for key, moved in cases.items():
                q = plan["funding"](links, centres, moved, key == "control")
                if key == "inside":
                    q[1739] -= 1
                    q[1574] = q.get(1574, 0) + 1
                b = reserve(clean, q)
                advance_reserved(b, q, reverse=back)
                assert (
                    b.settled
                    and not b.remaining
                    and all(b.stock[u] == 1 for u in links)
                )
                signed = [[u, b.words(u).tobytes().hex()] for u in sorted(rim)]
                start = b.credit + b.debit
                c = reserve(b, audit)
                advance_reserved(c, audit, reverse=back)
                assert (
                    c.settled
                    and not c.remaining
                    and all(c.stock[u] == 1 for u in links)
                )
                reports = [
                    [u, first(b.words(u)), first(c.words(u)[start[u] :])]
                    for u in sorted(inner)
                ]
                rows[key] = [signed, reports]
            if back:
                assert results[-1] == [rev, rows]
            else:
                results.append([rev, rows])
            print(rev, back, flush=True)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "moments.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
