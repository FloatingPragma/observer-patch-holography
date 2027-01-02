"""Acquire the first response at 4300 and the no-feedback controls."""

from gzip import compress, decompress
from json import dumps
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
W = 4300
B = 4720


def acquire():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    rd = run_path(str(HERE / "first_response.py"))
    sink, links, hand, book, paths, panel = rd["inputs"]()
    joint = {732: 8192, 2124: 8192}
    out = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        for back in (False, True):
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            assert base.settled and not base.remaining
            assert all(
                base.stock[u] == 1
                and list(base.sent[u]) == book[u][:3]
                and base.credit[u] == sum(book[u][3:])
                for u in links
            )
            size = base.credit + base.debit
            assert base.credit[W] == 370 and base.credit[B] == 329
            runs = []
            for h, p in paths.items():
                if h == W or W not in p:
                    continue
                # There can be one empty half-visit before the first payment.
                lab = reserve(base, [h, W])
                advance_reserved(lab, [h], limit=p.index(W) + 1, reverse=back)
                cut = int(size[W]) + 2
                if lab.debit[W] == base.debit[W]:
                    advance_reserved(lab, limit=1, reverse=back)
                assert lab.credit[W] == 371 and lab.debit[W] == base.debit[W] + 1
                assert lab.stock[W] == 1 and not lab.settled
                # Neither 5170 nor 4720 receives the initial issue of W.
                # Their pre-grant credit counts are native and independently
                # compared with the directed prefix ending at W's first receipt.
                early = p[1 : p.index(W)]
                for u in (5170, B):
                    assert lab.credit[u] - base.credit[u] == early.count(u)
                # Read only through the first subsequent posting.
                advance_reserved(lab, [W], limit=2, reverse=back)
                assert lab.funding_log[W, cut] == (1,)
                word = lab.words(W)[size[W] : cut + 1].tobytes()
                assert len(word) == 3
                expected = (
                    3
                    if word[2] % 8 >= 3
                    or sorted(links[W], reverse=rev)[word[0] % 8 - 3] == 4511
                    else 0
                )
                for u in (5170, B):
                    assert early.count(u) >= 3 if expected else early.count(u) == 0
                runs.append([h, word.hex()])
            controls = []
            for u, hs in [(W, panel), (B, (3142, 5873, 6114, 3323))]:
                for h in hs:
                    lab = reserve(base, [u, h])
                    advance_reserved(lab, [h, u], reverse=back)
                    assert lab.settled and not lab.remaining
                    assert lab.funding_log[u, int(size[u])] == (1,)
                    controls.append([u, h, lab.words(u)[size[u] :].tobytes().hex()])
            print(
                "Priority, traversal, triggered, preload",
                rev,
                back,
                len(runs),
                len(controls),
                flush=True,
            )
            if back:
                assert out[-1] == [rev, runs, controls]
            else:
                out.append([rev, runs, controls])
    return out


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")
    data = compress(dumps(acquire(), separators=(",", ":")).encode(), mtime=0)
    archive = HERE / "first_response.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as target:
            target.write(data)
    else:
        assert decompress(data) == decompress(archive.read_bytes())
