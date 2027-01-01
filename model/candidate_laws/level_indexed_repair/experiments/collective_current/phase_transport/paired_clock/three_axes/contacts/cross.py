"""What C, R and S predict from incoming clock marks on matched trials."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READER = run_path(str(HERE / "read.py"))
RUN = READER["RUN"]
DIGEST = "a7d3fa5a9d53af691bc980d918b593cdf1d2c068c98be9c5a2007bf55aa82cfd"
TRANSFER = "0bbcdf0e754b4501badf4e85c3c0c0f9b0402720babed7c431dc1bbfa026b39e"


def forecast(prefix):
    """The first six marks alone select an entire predicted reading."""
    assert len(prefix) == 6
    k = next(i for i, n in enumerate(prefix) if n)
    return k+1, prefix[k], [
        prefix[k] + 3*((i-k)//3) for i in range(6, 24)
    ]


def predictions(marks, payers):
    """Report what each rule predicts, without reading any mark after six."""
    first, start, _ = forecast(marks[:6])
    source = payers[first-1]
    value = marks[5]
    for i, payer in enumerate(payers[6:], 6):
        value += 3*(payer == source)
        yield marks[5]+i-5, start+3*((i+1-first)//3), value


def audit(transfer):
    """After scoring, open the partner's book to test the timing residual."""
    path = HERE / ("transfer.json.gz" if transfer else "cross.json.gz")
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == (TRANSFER if transfer else DIGEST)
    stats = Counter()
    errors = []
    readers = RUN["C"], RUN["S"], RUN["R"], RUN["S"]
    cases = RUN["transfers"]() if transfer else RUN["settings"]()
    for trial, design in zip(json.loads(raw), cases, strict=True):
        settings, (left, right), pairs, words = trial
        assert tuple(settings) == design
        level, rot = design[0], design[1] if transfer else 1
        assert len(left) == len(right) == 2 and (level == 202 or left == right)
        assert all(len(bytes.fromhex(f)) == 32 for f in left+right)
        _, sites, keep, _, offsets = RUN["LAB"]["panel"](level, rot, False)
        books = dict(zip(keep, words, strict=True))

        def operations(x):
            return [k & 7 for k in bytes.fromhex(books[x])]

        for j, x in enumerate(readers):
            marks = pairs[j//2][j%2]
            payers = [k for k in operations(x) if k >= 3]
            assert len(payers) == len(marks) >= 24
            guesses = list(predictions(marks[:6], payers))
            for i, (unit, period, contact) in enumerate(guesses, 6):
                group = level, i >= 24
                stats[group, "total"] += 1
                stats[group, "unit"] += unit == marks[i]
                stats[group, "period"] += period == marks[i]
                stats[group, "contact"] += contact == marks[i]
                if contact != marks[i]:
                    errors.append(i+1)

            y = readers[j ^ 1]
            outgoing = operations(y)
            door = next(k for k in range(3)
                        if RUN["LAB"]["step"](y, k+offsets[sites[y]]) == x)
            stamps, balance = [], []
            credit = 0
            for k, op in enumerate(outgoing, 1):
                credit += op >= 3
                if op == door:
                    stamps.append(credit)
                    balance.append(2*credit-k)  # receipts minus issues
            source = payers[forecast(marks[:6])[0]-1]
            # Only the audit uses the apparatus ranks to identify the peer.
            c, s, r = design[-3:]
            assert source == 3 + (c-1, s-3, r-4, 2)[j]
            count = 0
            for i, payer in enumerate(payers):
                count += payer == source
                assert marks[i] == (stamps[count-1] if count else 0)
                if i == 5:
                    assert count > 0
                    anchor = balance[count-1]
                if i >= 6:
                    assert marks[i]-guesses[i-6][2] == balance[count-1]-anchor
            assert count == len(stamps)
    return stats, min(errors, default=None)


def compare():
    original = gzip.decompress(RUN["PATH"].read_bytes())
    raw = gzip.decompress((HERE / "cross.json.gz").read_bytes())
    assert sha256(original).hexdigest() == READER["DIGEST"]
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    seen = {}
    for orig, trial, design in zip(json.loads(original), json.loads(raw),
                                   RUN["settings"](), strict=True):
        settings, fingerprints, pairs, words = trial
        level, c, s, r = design
        assert settings == orig[0] and tuple(settings) == design
        assert words == orig[-1]
        left, right = fingerprints
        assert len(left) == len(right) == 2 and (level == 202 or left == right)
        assert all(len(bytes.fromhex(f)) == 32 for f in left+right)
        keep = RUN["LAB"]["panel"](level, 1, False)[2]
        (at_c, from_c), (at_r, from_r) = pairs
        local = words[keep.index(RUN["S"])], tuple(from_c), tuple(from_r)
        assert local == seen.setdefault((level, s), local)
        records = [at_c, from_c, at_r, from_r]
        forecasts = [forecast(row[:6]) for row in records]
        decoded = forecasts[0][0], forecasts[1][0]+1, forecasts[2][0]+3
        assert decoded == (c, s, r)
        assert [f[1] for f in forecasts] == [1, 3, 3, 3] and forecasts[3][0] == 4
        for row, (_, _, guess) in zip(records, forecasts, strict=True):
            assert len(row) >= 24
            stats[level, "scored"] += len(guess)
            stats[level, "right"] += sum(a == b for a, b in zip(row[6:24], guess, strict=True))
    for level in (5, 202):
        assert seen[level, 3] != seen[level, 4]
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(compare())
    for transfer in (False, True):
        print(audit(transfer))
