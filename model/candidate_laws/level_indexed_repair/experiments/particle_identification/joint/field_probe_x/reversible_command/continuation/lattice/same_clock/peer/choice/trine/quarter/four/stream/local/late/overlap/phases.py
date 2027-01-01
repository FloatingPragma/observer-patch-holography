"""Change one return phase by remote payments on the sender's own clock."""

from gzip import compress, decompress
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
H = run_path(str(HERE / "held.py"))
OP = H["OPS"]
IDS = H["IDS"]
TESTS = ((75, 285, 1), (29, 2280, 1), (46, 1140, 1), (27, 380, 3), (27, 380, 1))
ARCHIVE = HERE / "phases.json.gz"


def trial(b, reverse, u, cut, size):
    t = OP["reserve"](b, {0: H["PAID"], u: size})
    OP["advance_reserved"](t, {0: H["PAID"]}, limit=0)
    while t.credit[u] - b.credit[u] < cut:
        d = cut - int(t.credit[u] - b.credit[u])
        t.advance(limit=max(1, 2 * ((d - 1) // 3)), reverse=reverse)
        assert not t.settled
    assert t.credit[u] - b.credit[u] == cut
    stop = int(len(t.words(u)) - len(b.words(u)))
    OP["advance_reserved"](t, {u: size}, reverse=reverse)
    assert t.settled and not t.remaining
    return dict(
        u=u,
        grant=size,
        receipt=cut,
        stop=stop,
        words=[t.words(v)[len(b.words(v)) :].tobytes().hex() for v in IDS],
        marks=(t.front[0, b.credit[0] : t.credit[0]] - b.credit[5]).tolist(),
    )


def acquire(rev, reverse):
    b = H["fresh"](rev, reverse)
    return [trial(b, reverse, *test) for test in TESTS]


def main():
    results = []
    for rev in [False, True]:
        jobs = acquire(rev, False)
        assert jobs == acquire(rev, True)
        results.append(jobs)
        print(rev, [v["stop"] for v in jobs], flush=True)
    raw = H["encode"](results)
    if sys.argv[1:]:
        with ARCHIVE.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(ARCHIVE.read_bytes())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates once.")
    main()
