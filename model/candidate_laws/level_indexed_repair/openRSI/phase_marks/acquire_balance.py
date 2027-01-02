"""Use ordinary clearance and one admission to read 10's balance from two relays."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
FIRST = run_path(str(HERE / "acquire_parity.py"))
CAPS = (91, 88, 76, 73, 61, 58, 48, 45, 37, 34, 33, 30, 20, 17, 5, 2)


def collector_limits():
    triple = run_path(str(FIRST["SKY"] / "triple.py"))
    panel = triple["load"](triple["EX"] / "two_readings.json.gz", triple["PANEL"])
    drives = triple["load"](FIRST["SKY"] / "drives.json.gz", triple["DRIVES"])
    r, q = next((r, q) for r, q in zip(panel, drives, strict=True) if r[2] == r[3])
    word = triple["decode"](r, q[3])[10]
    return [
        (j, 103 + sum(1 if a > 0 else -1 for a in word[:j]))
        for j, peer in enumerate(word, 1)
        if peer == -42
    ]


def capture(all_cuts):
    limits = (
        collector_limits() if all_cuts else list(zip(FIRST["ENDS"], CAPS, strict=True))
    )
    lib = run_path(str(FIRST["SKY"] / "drives.py"))
    panel = lib["PANEL"]
    old = json.loads(decompress((FIRST["SKY"] / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q) for r, q in zip(panel["records"](), old, strict=True)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]
        ten = int(idx[10])

        def positions(b):
            return {u: int(b.credit[u] + b.debit[u]) for u in sites}

        def suffix(b, cuts):
            return [b.words(u)[cuts[u] :].tobytes().hex() for u in sites]

        before = positions(bank)
        bank.advance(reverse=reverse)
        ref = saved[key][1]
        assert bank.settled and suffix(bank, before) == ref[0]
        cuts = positions(bank)
        records = []
        for d in range(101 if all_cuts else 17):
            parent = reserve(bank, {ten: 103})
            initial = 103 - d if all_cuts else 87
            advance_reserved(parent, {ten: initial}, limit=0, reverse=reverse)
            assert parent.funding_log[ten, cuts[ten]] == (initial,)

            def run_to(j):
                while positions(parent)[ten] - cuts[ten] < j:
                    assert not parent.settled
                    advance_reserved(parent, limit=1, reverse=reverse)
                assert positions(parent)[ten] == cuts[ten] + j

            run_to(3)
            if not all_cuts and d < 16:
                advance_reserved(parent, {ten: 16 - d}, limit=0, reverse=reverse)
                assert parent.funding_log[ten, cuts[ten] + 3] == (16 - d,)
            for j, cap in limits:
                if d > cap:
                    break
                run_to(j)
                base = positions(parent)
                prefix = suffix(parent, cuts)
                assert all(y.startswith(x) for x, y in zip(prefix, ref[3], strict=True))
                assert parent.remaining[ten] == d and parent.stock[ten] == 1 + cap - d
                child = reserve(parent, [ten])
                advance_reserved(child, reverse=reverse)
                assert child.settled and all(child.stock[i] == 1 for i in sites)
                reply = suffix(child, base)
                start = positions(child)
                advance_reserved(child, [ten], reverse=reverse)
                assert child.settled and child.remaining[ten] == d
                assert child.funding_log[ten, start[ten]] == (1,)
                answer = suffix(child, start)
                records.append([d, j, [len(x) // 2 for x in prefix], reply, answer])
        if reverse:
            assert records == results[key]
        else:
            results[key] = records
        print(key, "reverse", reverse, "stops", len(records), flush=True)

    for row in lib["T"]["acquire"](
        jobs=FIRST["KEYS"], orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, results[key]] for key in FIRST["KEYS"]]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    for mode, name in enumerate(["balance_replies.json.gz", "all_balances.json.gz"]):
        raw = json.dumps(capture(mode), separators=(",", ":")).encode()
        print(name, len(raw), sha256(raw).hexdigest(), flush=True)
        target = HERE / name
        if sys.argv[1:] and not target.exists():
            with target.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(target.read_bytes()) == raw
