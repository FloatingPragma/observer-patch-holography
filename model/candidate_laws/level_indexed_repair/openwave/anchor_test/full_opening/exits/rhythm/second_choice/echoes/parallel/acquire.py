"""Read the four local launch choices and controls on the settled 1477 opening."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[7]
SHELLS = LAW / "openRSI/thermal/shells"
PLAN = "a2a39250794f70fc5d73e7da09158aeb8be02892a4d3c35e7fde23ffa1b13640"
MENU = ((5170, 1), (5170, 4), (4720, 1), (4300, 1))


def setup():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    first = run_path(str(SHELLS / "first_response.py"))
    sink, links, hand, book, paths, _ = first["inputs"]()
    chosen = {h: p for h, p in sorted(paths.items()) if p.count(4720) >= 6}
    assert len(chosen) == 43 and set(chosen).isdisjoint([5170, 4720])
    return sink, links, hand, book, chosen


def disjoint(p, u, j):
    a, b, c = [i for i, v in enumerate(p) if i and v == u][j - 1 : j + 2]
    return set(p[a + 1 : b]).isdisjoint(p[b + 1 : c])


def collect(steps=False):
    import numpy as np

    sys.path.insert(0, str(LAW))
    from opening import prepare
    from engine import Settlement
    from continuation import reserve, advance_reserved

    sink, links, hand, book, paths = setup()
    if steps:
        assert (
            sha256((HERE / "STEPS_PLAN.md").read_bytes()).hexdigest()
            == "44c01240aaef2d8c422f87e3128579be0f601c93aad6faf1d1c335f33134a1d9"
        )
    joint = {732: 8192, 2124: 8192}
    rows = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert op.sink == sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        base = reserve(Settlement(op).advance(), joint)
        advance_reserved(base, joint)
        assert base.settled and not base.remaining
        assert all(
            base.stock[u] == 1
            and list(base.sent[u]) == book[u][:3]
            and int(base.credit[u]) == sum(book[u][3:])
            for u in links
        )
        size = base.debit + base.credit

        for u, j in MENU[:2] if steps else MENU:
            for h, p in paths.items():
                if steps and not disjoint(p, u, j):
                    continue
                cut = [i for i, v in enumerate(p) if i and v == u][j - 1]
                for delay, extra in (
                    (d, n) for d in (0, 1) for n in ((1, 2) if steps else (0,))
                ):
                    lab = reserve(base, [h, u] + [4945] * extra)
                    advance_reserved(lab, [h], limit=0)
                    while lab.credit[u] - base.credit[u] < j:
                        assert not lab.settled
                        advance_reserved(lab, limit=1)
                    if delay:
                        advance_reserved(lab, limit=1)
                    assert (
                        lab.credit[u] - base.credit[u] == j
                        and lab.debit[u] - base.debit[u] == j - 1 + (h == u) + delay
                    )
                    assert lab.debit.sum() - base.debit.sum() == cut + delay
                    pos = int(lab.credit[u] + lab.debit[u])
                    if extra:
                        prior = int(lab.credit[4945])
                        advance_reserved(lab, [u], limit=1 + delay)
                        assert lab.credit[4945] == prior + 1
                        slot = int(lab.words(4945)[-1]) % 8 - 3
                        assert slot >= 0 and op.priority[4945, slot] == u
                        advance_reserved(lab, [4945] * extra)
                    else:
                        advance_reserved(lab, [u])
                    assert lab.funding_log[u, pos] == (1,)
                    assert lab.settled and not lab.remaining
                    end = lab.credit + lab.debit
                    signed = [
                        [int(v), lab.words(v)[size[v] :].tobytes().hex()]
                        for v in np.flatnonzero((end > size) & op.active)
                    ]
                    rows.append(
                        [
                            rev,
                            u,
                            j,
                            h,
                            delay,
                            pos - int(size[u]),
                            *([extra] if steps else []),
                            signed,
                        ]
                    )
            print(
                "Priority",
                rev,
                "worker",
                u,
                "receipt",
                j,
                "total",
                len(rows),
                flush=True,
            )
    return rows


if __name__ == "__main__":
    steps = "--steps" in sys.argv[1:]
    if steps:
        sys.argv.remove("--steps")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes only an absent file.")
    raw = json.dumps(collect(steps), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    dest = HERE / ("steps.json.gz" if steps else "returns.json.gz")
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(dest.read_bytes()) == raw
