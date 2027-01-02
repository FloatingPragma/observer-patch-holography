"""Replay selected delayed admissions at 10 and a later probe at 40."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SKY = HERE.parents[1] / "experiments/tidal_shape/registration/sky"
KEYS = [(pr, 0, 0, 0, 113, 118) for pr in (False, True)]
ENDS = (18, 21, 45, 48, 72, 75, 95, 98, 114, 117, 122, 125, 145, 148, 172, 175)


def plans():
    yield "immediate", {0: 103}
    for bit in (0, *(1 << i for i in range(16)), 65535, 21845, 43690):
        grants = {j: 1 for i, j in enumerate(ENDS) if bit & (1 << i)}
        if len(grants) < 16:
            grants[3] = 16 - len(grants)
        yield str(bit), {0: 87, **grants}
    yield "two", {0: 101, 175: 2}
    yield "late", {0: 100, -1: 3}  # supply three only after first clearance


def capture(extra=False):
    lib = run_path(str(SKY / "drives.py"))
    panel = lib["PANEL"]
    old = json.loads(decompress((SKY / "drives.json.gz").read_bytes()))
    saved = {tuple(r[:6]): (r, q) for r, q in zip(panel["records"](), old, strict=True)}
    results = {}

    def inspect(key, bank, idx, reverse):
        from continuation import advance_reserved, reserve

        sites = [int(idx[u]) for u in lib["T"]["U"]]
        ten, forty = int(idx[10]), int(idx[40])

        def positions(b):
            return {u: int(b.credit[u] + b.debit[u]) for u in sites}

        def suffix(b, cuts):
            assert b.settled and all(b.stock[u] == 1 for u in sites)
            return [b.words(u)[cuts[u] :].tobytes().hex() for u in sites]

        before = positions(bank)
        bank.advance(reverse=reverse)
        ref = saved[key][1]
        assert suffix(bank, before) == ref[0]
        cuts = positions(bank)
        replies = []
        cases = [
            ("separate", {0: 40, 68: 3, 72: 2, 75: 58}),
            ("inside", {0: 40, 70: 3, 73: 2, 75: 58}),
        ]
        for tag, plan in cases if extra else plans():
            visits = []
            child = reserve(bank, {ten: 103})
            grants = []

            def posted():
                return int(child.debit[ten] + child.credit[ten]) - cuts[ten]

            def admit(n):
                j = posted()
                advance_reserved(child, {ten: n}, limit=0, reverse=reverse)
                assert child.funding_log[ten, j + cuts[ten]][-1] == n
                grants.append((j, n))

            admit(plan[0])
            for j in sorted(k for k in plan if k > 0):
                while posted() < j:
                    assert not child.settled
                    before_visit = posted()
                    advance_reserved(child, limit=1, reverse=reverse)
                    if before_visit != posted() and 69 <= before_visit < 75:
                        visits.append((before_visit + 1, posted()))
                assert posted() == j
                admit(plan[j])
            if -1 in plan:
                advance_reserved(child, reverse=reverse)
                assert child.settled
                admit(plan[-1])
            advance_reserved(child, reverse=reverse)
            assert not child.remaining
            words = suffix(child, cuts)
            if tag != "late":
                assert words == ref[3]
            else:
                assert words != ref[3]
            start = positions(child)
            probe = reserve(child, {forty: 26})
            advance_reserved(probe, {forty: 26}, reverse=reverse)
            echo = suffix(probe, start)
            assert echo == ref[7]
            record = [tag, grants, words, echo]
            if extra:
                record.append(visits)
            replies.append(record)
        if reverse:
            assert replies == results[key]
        else:
            results[key] = replies
        print(key, "reverse", reverse, "replies", len(replies), flush=True)

    for row in lib["T"]["acquire"](
        jobs=KEYS, orders=panel["orders"], stop_at=panel["stop"], after=inspect
    ):
        assert row == saved[tuple(row[:6])][0]
    return [[key, results[key]] for key in KEYS]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    for mode, name in enumerate(["parity_grants.json.gz", "stop_72.json.gz"]):
        raw = json.dumps(capture(mode), separators=(",", ":")).encode()
        print(name, len(raw), sha256(raw).hexdigest(), flush=True)
        target = HERE / name
        if sys.argv[1:] and not target.exists():
            with target.open("xb") as f:
                f.write(compress(raw, mtime=0))
        assert decompress(target.read_bytes()) == raw
