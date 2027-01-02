"""Read one representative per reachable paired burst on opening 1486."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
SKY = LAW / "experiments/tidal_shape/registration/sky"
KEYS = [(pr, 0, 0, c, 113, 118) for pr in (False, True) for c in (0, 1)]


def capture():
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    rows = panel["records"]()
    initial = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q[0]) for r, q in zip(rows, initial, strict=True)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        loc = [int(idx[i]) for i in lib["T"]["U"]]

        def positions(b):
            return [int(b.credit[i] + b.debit[i]) for i in loc]

        def new(b, cuts):
            return [
                b.words(u)[k:].tobytes().hex() for u, k in zip(loc, cuts, strict=True)
            ]

        cuts = positions(bank)
        bank.advance(reverse=reverse)
        assert bank.settled and new(bank, cuts) == saved[key][1]
        assert all(bank.stock[u] == 1 for u in loc)
        assert not getattr(bank, "remaining", {})
        grants = [int(idx[u]) for u in (10, 3)]
        # Independent native check of the two minimum schedules on the
        # actual starting lane. Let the alternate lane stay a control.
        c = key[3]
        opened = int(bank.progress[0] % 2)
        plan = run_path(str(HERE / "anytime.py"))["WITNESS"][c, opened]
        child = reserve(bank, dict.fromkeys(grants, 20))
        cuts = positions(bank)
        for j, (t, a, b) in enumerate(plan):
            lim = plan[j + 1][0] - t if j + 1 < len(plan) else -1
            batch = dict(zip(grants, (a, b), strict=True))
            advance_reserved(child, batch, limit=lim, reverse=reverse)
        assert child.settled and not child.remaining
        cycles = json.loads(decompress((HERE / "cycles.json.gz").read_bytes()))
        data = next(ws for k, _, ws in cycles if tuple(k) == key)
        assert new(child, cuts) == ["".join(w[i] for w in data[:20]) for i in range(8)]
        if c == 0:
            search = run_path(str(HERE / "anytime.py"))
            h = tuple(int(bank.hand[i]) for i in loc)
            slots = search["D"]["PLAN"]["slots"](key[0])
            words = tuple(b"".join(bytes.fromhex(w[i]) for w in data) for i in range(8))
            for target_hits in ((), (6,), (39,)):
                actions = search["reader"](words, h, slots, 40, (opened, target_hits))
                child = reserve(bank, dict.fromkeys(grants, 40))
                for j, (t, a, b) in enumerate(actions):
                    assert int(child.progress[0] - bank.progress[0]) == t
                    lim = actions[j + 1][0] - t if j + 1 < len(actions) else -1
                    batch = dict(zip(grants, (a, b), strict=True))
                    advance_reserved(child, batch, limit=lim, reverse=reverse)
                assert child.settled and not child.remaining
                assert new(child, cuts) == list(map(bytes.hex, words))
                pending = False
                hits = []
                issue = 0
                for k, x in enumerate(words[5], cuts[5]):
                    pending = pending or bool(child.funding_log.get((loc[5], k)))
                    if x < 3:
                        issue += 1
                        if pending and x == 1:
                            hits.append(issue)
                        pending = False
                assert tuple(hits) == target_hits and issue == 78
            print(key, "native hit schedules verified", flush=True)
        rooms = {(0, opened): bank}
        records = []
        for d in range(40):
            for lane in range(2):
                if (d, lane) not in rooms:
                    continue
                start = rooms.pop((d, lane))
                cuts = positions(start)
                for n in range(1, 41 - d):
                    batch = dict.fromkeys(grants, n)
                    child = reserve(start, batch)
                    advance_reserved(child, batch, reverse=reverse)
                    assert child.settled and not child.remaining
                    assert all(child.stock[u] == 1 for u in loc)
                    for site in grants:
                        assert child.funding_log[site, cuts[loc.index(site)]] == (n,)
                    after = int(child.progress[0] % 2)
                    target = rooms.setdefault((d + n, after), child)
                    assert positions(child) == positions(target)
                    assert all(child.hand[u] == target.hand[u] for u in loc)
                    records.append([d, lane, n, after, new(child, cuts)])
        assert all(d == 40 for d, _ in rooms)
        assert all(bank.hand[u] == b.hand[u] for b in rooms.values() for u in loc)
        info = [[int(i % 2) for i in loc], records]
        if reverse:
            assert info == results[key]
        else:
            results[key] = info
            print(key, len(records), "arcs", flush=True)

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, *results[key]] for key in KEYS]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    raw = json.dumps(capture(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest(), flush=True)
    target = HERE / "bursts.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
