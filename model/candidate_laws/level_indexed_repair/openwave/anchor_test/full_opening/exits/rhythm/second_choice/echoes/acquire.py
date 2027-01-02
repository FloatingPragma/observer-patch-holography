"""Acquire local signed echo prefixes with and without a withheld grant."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[6]
SHELLS = LAW / "openRSI/thermal/shells"


def settings():
    first = run_path(str(SHELLS / "first_response.py"))
    sink, links, hand, book, paths, panel = first["inputs"]()
    windows = {}
    pairs = set()
    for h in panel:
        p = paths[h]
        a, _, b, c, _ = [i for i, v in enumerate(p) if v == 4300]
        windows[h] = (p[a : b + 1], p[b : c + 1])
        for u, v in zip(p[a:c], p[a + 1 : c + 1], strict=True):
            pairs.add(tuple(sorted((u, v))))
    centres = sorted(
        u for u in links if sum(tuple(sorted((u, v))) in pairs for v in links[u]) >= 2
    )
    assert len(pairs) == 182 and len(centres) == 118
    assert all(sink not in links[u] for u in centres)
    start = {u: (hand[u] + sum(book[u][:3])) % 3 for u in links}
    return sink, links, hand, book, start, centres, pairs, windows


def grants(u, links, start):
    vs = links[u]
    need = {v: (links[v].index(u) - start[v]) % 3 for v in vs}
    yield "full", {v: 2 for v in vs}
    yield "minimum", need
    for v, n in need.items():
        if n:
            yield "withhold", {**need, v: 0}
            break


RINGS = (
    (4093, 4294, 4505, 4720, 4509, 4298),
    (4095, 4298, 4509, 4724, 4511, 4300),
    (4511, 4724, 4945, 5170, 4947, 4726),
)
STATIONS = (5170, 4720, 4300)


def intervals():
    paths = run_path(str(SHELLS / "first_response.py"))["inputs"]()[4]
    for h, p in paths.items():
        for u in STATIONS:
            visits = [i for i, v in enumerate(p) if i and u == v]
            for j, (a, b) in enumerate(zip(visits, visits[1:])):
                yield (h, u, j), p[a : b + 1]


def extended(links):
    edges = {tuple(sorted(pair)) for key, p in intervals() for pair in zip(p, p[1:])}
    centres = sorted(
        u for u in links if sum(tuple(sorted((u, v))) in edges for v in links[u]) >= 2
    )
    assert len(centres) == 130 and len(edges) == 203
    return centres, edges


def courses(links, start):
    for ring in RINGS:
        for i in range(6):
            r = ring[i:] + ring[:i]
            hops = [(r[k], r[j]) for k, j in [(1, 2), (5, 4), (2, 3), (4, 3)]]
            need = {v: (links[v].index(w) - start[v]) % 3 for v, w in hops}
            yield r, "full", {v: 2 for v in need}
            yield r, "minimum", need
            for v in (r[2], r[4]):
                if need[v]:
                    yield r, "withhold", {**need, v: 0}
                    break


def acquire(extra=False):
    sys.path.insert(0, str(LAW))
    from continuation import reserve, advance_reserved
    from engine import Settlement
    from opening import prepare

    sink, links, hand, book, start, centres, _, _ = settings()
    if extra:
        centres = sorted(set(extended(links)[0]) - set(centres))
        assert len(centres) == 12 and all(sink not in links[u] for u in centres)
    joint = {732: 8192, 2124: 8192}
    results = []
    for rev in (False, True):
        op = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert sink == op.sink and all(
            list(op.near[u]) == links[u] and op.hand[u] == hand[u] for u in links
        )
        for back in (False, True):
            base = reserve(Settlement(op).advance(reverse=back), joint)
            advance_reserved(base, joint, reverse=back)
            size = base.credit + base.debit
            assert base.settled and not base.remaining
            assert all(
                base.stock[u] == 1
                and int(base.credit[u]) == sum(book[u][3:])
                and list(base.sent[u]) == book[u][:3]
                for u in links
            )
            rows = []
            for u in centres:
                vs = links[u]
                for case, counts in grants(u, links, start):
                    lab = reserve(base, {u: 3, **counts})
                    advance_reserved(lab, {u: 3}, limit=1, reverse=back)
                    if lab.debit[u] == base.debit[u]:
                        advance_reserved(lab, limit=1, reverse=back)
                    assert lab.debit[u] == base.debit[u] + 3
                    assert all(lab.credit[v] == base.credit[v] + 1 for v in vs)
                    advance_reserved(lab, counts, limit=1, reverse=back)
                    assert not lab.remaining
                    near = [lab.words(v)[size[v] :].tobytes().hex() for v in vs]
                    advance_reserved(lab, limit=1, reverse=back)
                    word = lab.words(u)[size[u] :].tobytes()
                    assert int(lab.debit[u]) >= int(base.debit[u]) + 4
                    k = next(i for i, x in enumerate(word) if i >= 3 and x % 8 < 3)
                    rows.append(
                        [u, case, [counts[v] for v in vs], word[: k + 1].hex(), near]
                    )
            if extra:
                for r, case, counts in courses(links, start):
                    u = r[0]
                    lab = reserve(base, {u: 3, **counts})
                    advance_reserved(lab, {u: 3}, limit=1, reverse=back)
                    if lab.debit[u] == base.debit[u]:
                        advance_reserved(lab, limit=1, reverse=back)
                    assert lab.debit[u] == base.debit[u] + 3
                    for pair in [(r[1], r[5]), (r[2], r[4])]:
                        assert all(
                            lab.credit[v] == base.credit[v] + 1
                            and lab.debit[v] == base.debit[v]
                            for v in pair
                        )
                        advance_reserved(
                            lab, {v: counts[v] for v in pair}, limit=1, reverse=back
                        )
                    assert not lab.remaining
                    raw = [lab.words(v)[size[v] :].tobytes() for v in r]
                    dest = r[3]
                    advance_reserved(lab, limit=1, reverse=back)
                    assert lab.debit[dest] > base.debit[dest]
                    raw[3] += lab.words(dest)[
                        size[dest] + len(raw[3]) : size[dest] + len(raw[3]) + 1
                    ].tobytes()
                    rows.append(
                        [list(r), case, list(counts.values()), [w.hex() for w in raw]]
                    )
            if back:
                assert results[-1] == rows
            else:
                results.append(rows)
            print("Priority", rev, "traversal", back, "prefixes", len(rows), flush=True)
    return results


if __name__ == "__main__":
    extra = "--loops" in sys.argv[1:]
    if extra:
        sys.argv.remove("--loops")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the absent archive.")
    raw = json.dumps(acquire(extra), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    dest = HERE / ("loops.json.gz" if extra else "echoes.json.gz")
    if sys.argv[1:]:
        with dest.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(dest.read_bytes()) == raw
