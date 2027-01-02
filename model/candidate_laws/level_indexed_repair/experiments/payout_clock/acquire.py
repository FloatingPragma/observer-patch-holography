"""Native command-one purchases. Use --record only for an absent archive."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SHELLS = HERE.parents[1] / "openRSI/thermal/shells"
SOURCE = run_path(str(SHELLS / "acquire_extra_ten.py"))
BATCHES = [(left, right, x) for left, right in (
    (5140, 5140), (5150, 5153), (6151, 5153), (5150, 6147)
) for x in (0, 1)] + [(5150, 5153, 2)]

TWINS = [batch for m in (30, 150, 210, 330) for batch in (
    (8*m, 8*m, 8*m, 8*m, 0, m), (7*m, 8*m, 8*m, 7*m, 3*m, 0)
)]


def capture(twins=False):
    peers = (21, 38, 10, 3, 8, 19) if twins else (21, 38, 10)
    batches = TWINS if twins else BATCHES
    for path, digest in SOURCE["PLAN"]["sha256"].items():
        assert sha256((SOURCE["LAW"] / path).read_bytes()).hexdigest() == digest
    sky = SOURCE["SKY"]
    drives = run_path(str(sky / "drives.py"))
    panel = drives["PANEL"]
    answers = panel["records"]()
    saved = json.loads(decompress((sky / "drives.json.gz").read_bytes()))
    check = {tuple(r[:6]): (r, s[0]) for r, s in zip(answers, saved, strict=True)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        homes = [int(idx[u]) for u in drives["T"]["U"]]
        ends = [int(idx[u]) for u in (19, 40)]
        assert ends == [bank.a.bea, 0]

        def cuts(b):
            return [int(b.credit[u] + b.debit[u]) for u in homes]

        def read(b, offset):
            return [b.words(u)[k:].tobytes().hex()
                    for u, k in zip(homes, offset, strict=True)]

        before = cuts(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and read(bank, before) == check[key][1]
        assert all(bank.stock[h] == 1 for h in homes)
        lo = [int(bank.credit[u]) for u in ends]
        start = [lo, bank.known[homes, ::-1].tolist(), bank.hand[homes].tolist(),
                 int(bank.progress[0]) % 2, [u % 2 for u in homes]]
        offset = cuts(bank)
        records = [key, start]
        for grants in batches:
            batch = {int(idx[u]): n for u, n in zip(peers, grants, strict=True)}
            trial = reserve(bank, batch)
            advance_reserved(trial, batch, reverse=reverse)
            assert trial.settled and not trial.remaining
            marks = [trial.front[1 - i, lo[i]:int(trial.credit[u])].tolist()
                     for i, u in enumerate(ends)]
            records.append([grants, read(trial, offset), marks])
        if reverse:
            assert results[key] == records
        else:
            results[key] = records

    for row in drives["T"]["acquire"](
        jobs=SOURCE["KEYS"], orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == check[tuple(row[:6])][0]
    return [results[key] for key in SOURCE["KEYS"]]


if __name__ == "__main__":
    args = sys.argv[1:]
    if not __debug__ or args not in ([], ["--record"], ["--twins"], ["--twins", "--record"]):
        raise SystemExit("Enable assertions. Optional --twins then --record for a new file.")
    twins = "--twins" in args
    target = HERE / ("twins.json.gz" if twins else "purchases.json.gz")
    raw = json.dumps(capture(twins), separators=(",", ":")).encode()
    if "--record" in args:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())
    print(len(raw), sha256(raw).hexdigest())
