"""Apply and reverse the change in one continuing release, with a moved-grant control."""

from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "phases.py"))
OP, H, IDS = P["OP"], P["H"], P["IDS"]
WEIGHT = (2144, 987, 376, 141, 47, 441, 147, 189, 63, 63)
FULL = (2, 0, 1, 1, 2, 0, 2, 0, 2, 2)
ARCHIVE = HERE / "restore.json.gz"


def trial(b, reverse, control):
    total = dict(zip(IDS[11:21], FULL, strict=True))
    total[29] += int(control)
    total[75] -= int(control)
    t = OP["reserve"](b, {0: 60000, **total})
    OP["advance_reserved"](t, {0: 60000}, limit=0)
    total[75] -= 1
    due = [(75, 285, 1)] + [
        (u, 12 * h, total[u])
        for u, h in zip(IDS[11:21], WEIGHT, strict=True)
        if total[u]
    ]
    log = []
    while due:
        need = min(c - int(t.credit[u] - b.credit[u]) for u, c, n in due)
        assert need > 0
        t.advance(limit=max(1, 2 * ((need - 1) // 3)), reverse=reverse)
        assert not t.settled
        add = {}
        for u, c, n in due[:]:
            credit = int(t.credit[u] - b.credit[u])
            if credit >= c:
                log.append([u, c, n, credit, len(t.words(u)) - len(b.words(u))])
                add[u] = n
                due.remove((u, c, n))
        if add:
            OP["advance_reserved"](t, add, limit=0)
    t.advance(reverse=reverse)
    assert t.settled and not t.remaining
    return dict(
        log=log,
        words=[t.words(v)[len(b.words(v)) :].tobytes().hex() for v in IDS],
        marks=(t.front[0, b.credit[0] : t.credit[0]] - b.credit[5]).tolist(),
    )


def acquire(rev, reverse):
    start = H["fresh"](rev, reverse)
    return [trial(start, reverse, c) for c in [False, True]]


def main():
    rows = []
    for rev in [False, True]:
        jobs = acquire(rev, False)
        assert jobs == acquire(rev, True)
        rows.append(jobs)
        print(rev, jobs[0]["log"], flush=True)
    raw = H["encode"](rows)
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(ARCHIVE.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
