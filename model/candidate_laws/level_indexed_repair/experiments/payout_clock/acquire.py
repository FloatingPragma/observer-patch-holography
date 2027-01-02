"""Native command-one purchases. Use --record only for an absent archive."""
from argparse import ArgumentParser
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELLS = HERE.parents[1] / "openRSI/thermal/shells"
SOURCE = run_path(str(SHELLS / "acquire_extra_ten.py"))
BATCHES = [(left, right, x) for left, right in (
    (5140, 5140), (5150, 5153), (6151, 5153), (5150, 6147)
) for x in (0, 1)] + [(5150, 5153, 2)]

TWINS = [batch for m in (30, 150, 210, 330) for batch in (
    (8 * m, 8 * m, 8 * m, 8 * m, 0, m), (7 * m, 8 * m, 8 * m, 7 * m, 3 * m, 0)
)]


WORKERS = (21, 38, 10, 3, 8, 19, 23, 40)
SINGLE = [tuple(1463 if v == u else 0 for v in WORKERS) for u in WORKERS]
RATES = [(0, 0, 0, 0, left, 0, right, 0) for n in (1950, 3900)
         for left, right in ((4 * n, n), (n, 4 * n), (5 * n // 2, 5 * n // 2))]
SHORT = [(0, 0, 0, 0, 9, 0, 0, 0), (0, 0, 4, 0, 14, 0, 0, 0)]
PATHS = [(30, 24, 39, 0, 20), (16, 13, 5, 15, 19), (4, 16, 41, 23, 1),
         (0, 40, 40, 0, 0), (17, 12, 11, 4, 20)]
CROSS = [(0, 1, 6, 5), (0, 0, 3, 11), (0, 2, 10, 0),
         (7, 3, 0, 2), (0, 1, 12, 1), (0, 0, 0, 12)]
LINE = [(37, 25, 32, 2, 5)]
PANELS = {"purchases": BATCHES, "twins": TWINS, "single": SINGLE, "rates": RATES,
          "short": SHORT, "paths": PATHS, "cross": CROSS, "line": LINE}


def capture(batches, sequence_length=1):
    peers = WORKERS[:len(batches[0])]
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
        parent = bank
        records = [key, start]
        for number, grants in enumerate(batches):
            if number % sequence_length == 0:
                bank = parent
            offset = cuts(bank)
            lo = [int(bank.credit[u]) for u in ends]
            batch = {int(idx[u]): n for u, n in zip(peers, grants, strict=True)}
            trial = reserve(bank, batch)
            advance_reserved(trial, batch, reverse=reverse)
            assert trial.settled and not trial.remaining
            marks = [trial.front[1 - i, lo[i]:int(trial.credit[u])].tolist()
                     for i, u in enumerate(ends)]
            records.append([grants, read(trial, offset), marks])
            bank = trial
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
    if not __debug__:
        raise SystemExit("Enable assertions.")
    parser = ArgumentParser(description=__doc__)
    panels = parser.add_mutually_exclusive_group()
    for name in sorted(PANELS.keys() - {"purchases"}):
        panels.add_argument("--" + name, action="store_const", const=name, dest="panel")
    parser.set_defaults(panel="purchases")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    target = HERE / (args.panel + ".json.gz")
    length = {"paths": len(PATHS), "cross": 3}.get(args.panel, 1)
    raw = json.dumps(capture(PANELS[args.panel], length), separators=(",", ":")).encode()
    if args.record:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(target.read_bytes())
    print(len(raw), sha256(raw).hexdigest())
