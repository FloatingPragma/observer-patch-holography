"""Ordinary stock-four windows for the withheld receiver test."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
FILE = HERE / "replies.json.gz"
SEEDS = range(86057, 86063)
EXTRA = HERE / "turnbacks.json.gz"
REPEAT = range(86063, 86069)
CENTRE = 123594
geometry = run_path(str(HERE / "joint_sphere.py"))


def replay(seeds):
    certificate = geometry["certificate"]()
    dist = geometry["region"]["region"](CENTRE // 2, 120)
    assert all(certificate[h] < 144 or d == 120 for h, d in dist.items())
    open_region = run_path(str(HERE / "gap_cones.py"))["prepare_region"]
    retained = [2 * h + b for h, d in dist.items() if d <= 9 and h % 257 != 139
                for b in (0, 1)]
    for seed in seeds:
        fingerprints = []
        for radius, reverse in ((118, False), (120, True)):
            run, ix = open_region(seed, radius, dist)
            run.advance(limit=106, reverse=reverse)
            assert not run.settled
            pages = {u: run.words(2 * ix[u // 2] + u % 2).tobytes().hex() for u in retained}
            if reverse:
                assert first == pages
            else:
                first = pages
            run.advance(reverse=reverse)
            assert run.settled
            fingerprints.append(run.fingerprint())
            del run
        print(seed, flush=True)
        yield seed, fingerprints, first


def sharp(level, gaps, reverse):
    from dataclasses import replace
    from engine import Settlement

    mirror = run_path(str(HERE / "mirror_run.py"))
    base, index = mirror["template"](level, reverse)
    account = replace(base, hand=base.hand.copy(), stock=base.stock.copy())
    c = mirror["reader"]["chart"](level)
    near = mirror["near"]
    x = c.home
    a, b, y = near(x)
    e = near(y)[(near(y).index(x) + 1) % 3]
    f = near(e)[(near(e).index(y) + 1) % 3]
    assert (c.distance[e], c.distance[f]) == (2, 3)

    def ix(h):
        return 2 * index[h] + 1 - c.distance[h] % 2

    for h, d in c.distance.items():
        if d % 2:
            account.stock[ix(h)] = 4
    for v in (a, b):
        account.stock[ix(v)] -= 1
        account.hand[ix(v)] = (near(v).index(x) + 1) % 3
    account.stock[ix(f)] -= gaps - 2
    account.hand[ix(f)] = (near(f).index(e) + 1) % 3
    account.hand[ix(x)] = near(x).index(y)
    account.hand[ix(e)] = (near(e).index(y) + 1) % 3
    account.hand[ix(y)] = (near(y).index(x) + 1) % 3
    bank = Settlement(account).advance(limit=3, reverse=reverse)
    words = [bank.words(ix(h)).tobytes().hex() for h in (x, a, b, y, e, f)]
    bank.advance(reverse=reverse)
    assert bank.settled
    return words, bank.fingerprint()


def controls():
    for level in (5, 202):
        for gaps in (2, 3):
            words, first = sharp(level, gaps, False)
            other, second = sharp(level, gaps, True)
            assert words == other
            if level == 5:
                assert first == second
            yield [level, gaps, words, first, second]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Run with assertions. Use --record only on first acquisition.")
    sys.path.insert(0, str(HERE.parents[2]))
    for batch, target in ((SEEDS, FILE), (REPEAT, EXTRA)):
        if sys.argv[1:] and target.exists():
            continue
        raw = json.dumps(list(replay(batch)), sort_keys=True, separators=(",", ":")).encode()
        if sys.argv[1:]:
            with target.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw
        print(target.name, sha256(raw).hexdigest())
    record = HERE / "reply_control.json"
    checks = list(controls())
    if sys.argv[1:] and not record.exists():
        with record.open("x", encoding="utf-8", newline="\n") as f:
            json.dump(checks, f, indent=2)
            f.write("\n")
    assert checks == json.loads(record.read_text(encoding="utf-8"))
