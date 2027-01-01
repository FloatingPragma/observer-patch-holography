"""Run the v0.1 bounded q97 U51 apparatus with a passive registration at 104 and 79."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "third_capture.py"))
BASE, step = LAB["BASE"], LAB["step"]
R = run_path(str(HERE / "read.py"))


def opening(b, idx):
    """Laboratory inputs to the proof only. Undo the whole-home permutation."""
    assert b.progress[0] % 2 == 0 and not b.mask.any()
    sites = {52, 54, 79, 104, 141, 180, 223, 227}
    for _ in range(15):
        sites |= {int(idx[u]) for v in sites for u in b.priority[idx[v]] if u >= 0}
    assert all(idx[idx[u]] == u for u in sites)
    return {
        str(u): dict(hand=int(b.hand[i]), extra=int(b.stock[i])-1,
                     credit=int(b.credit[i]), heard=int(b.known[i, 1]),
                     sent=b.sent[i].tolist(), out=idx[b.near[i]].tolist(),
                     **{"in": [int(idx[v]) if v >= 0 else -1 for v in b.priority[i]]})
        for u in sorted(sites) for i in [idx[u]]
    }


def prefixes(bank, reverse):
    """Enumerate the smallest funding per distinct pair of issue counts."""
    reserve = LAB["LAB"]["A"]["reserve"]

    def visit(b, path):
        if b.credit[180] >= 41:
            yield path
            return
        assert not b.settled and len(path) < 7 and b.progress[0] % 2 == 0
        # The bank has no pending grants. Copy via the law's continuation API.
        limits = [max(0, 4-int(b.stock[u])) for u in (52, 54)]
        assert all(b.stock[u] >= 1 for u in (52, 54))
        for x, y in product(*(range(k+1) for k in limits)):
            grants = {52: x, 54: y}
            child = reserve(b, grants)
            step(child, grants, limit=2, reverse=reverse)
            yield from visit(child, path + [(x, y)])

    yield from visit(bank, [])


def until(b, u, done):
    rows = []
    for t in b.journal(u):
        rows.append(t)
        if done(t):
            return rows
    raise AssertionError("short journal")


def record(b, idx, intern, *, include_peer):
    """Keep the same target tickets and journal cut in both experiments."""
    assert b.settled and not b.mask.any() and not b.remaining
    ends = {
        104: until(b, 0, lambda t: R["sends"](t, 0, 30)),
        141: until(b, 141, lambda t: R["sends"](t, 0, 23)),
        227: until(b, 227, lambda t: R["sends"](t, 0, 8)),
        180: until(b, 180, lambda t: t["clock"]["credit"] == 41),
    }
    if include_peer:
        ends[79] = until(b, 79, lambda t: t["clock"]["credit"] == 113)
    else:
        ends[192] = until(b, 192, lambda t: t["clock"]["credit"] == 25)
    for u, journal in ends.items():
        assert journal[0]["owner"] == b.a.address(int(idx[u]))
    return ends, dict(books={str(u): intern(s) for u, s in ends.items()},
                      tape=sha256(b.tape.tobytes()).hexdigest())


def collect(src, idx, rev, early, path, intern):
    """Repeat with the entire exact budget reserved and clear it through settlement."""
    budget = dict(zip((52, 54), map(sum, zip(*path)), strict=True))
    b, _, _ = LAB["LAB"]["prepare"](src, idx, rev, early, budget, 51)
    issued = None
    for x, y in path:
        step(b, {52: x, 54: y}, limit=2, reverse=rev)
        if issued is None and b.sent[0, 0] >= 30:
            prefix = until(b, 0, lambda t: R["sends"](t, 0, 30))
            issued = R["forecast"](prefix)
            assert b.credit[180] < 40
    assert issued is not None and not b.remaining and b.credit[180] >= 41
    step(b, reverse=rev)
    ends, run = record(b, idx, intern, include_peer=False)
    assert prefix == ends[104]
    # No dates from the controller or the laboratory enter the reader.
    assert issued[-1] == R["observed"](ends)
    return dict(grants=path, **run)


def control(src, idx, rev, early, site, intern):
    """Keep the budget fixed. Move one unit outside the two-buyer family."""
    extra = {int(idx[site]): 1}
    b, _, _ = LAB["LAB"]["prepare"](src, idx, rev, early, {52: 1, 54: 1, **extra}, 51)
    step(b, extra, limit=2, reverse=rev)
    step(b, {52: 1, 54: 1}, reverse=rev)
    _, run = record(b, idx, intern, include_peer=True)
    return run


def capture():
    data = {}
    seen = set()
    objects = {}

    def intern(obj):
        key = sha256(R["dump"](obj)).hexdigest()
        objects.setdefault(key, obj)
        return key

    for idx, rev, name, src in BASE["peer_sources"](79, anchor=104):
        if name not in LAB["LAB"]["SHORT"]:
            continue
        assert (idx[104], idx[79], idx[141], idx[180]) == (0, 79, 141, 180)
        for early in (0, 1):
            cut, _, _ = LAB["LAB"]["prepare"](src, idx, rev, early, {}, 51)
            fixture = opening(cut, idx)
            R["prove"](fixture)
            scans = [collect(src, idx, rev, early, path, intern)
                     for path in prefixes(cut, rev)]
            assert len(scans) == 152
            key = f"{name}/{early}"
            assert (key, rev) not in seen
            seen.add((key, rev))
            controls = {str(u): control(src, idx, rev, early, u, intern)
                        for u in (7, 48, 81)}
            panel = dict(cut=intern(fixture), runs=scans, controls=controls)
            assert data.setdefault(key, panel) == panel
            print(name, early, rev, len(scans), flush=True)
    assert seen == set(product(data, (False, True)))
    return R["dump"](dict(panels=data, objects=objects))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = capture()
    R["verify"](json.loads(raw))
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
