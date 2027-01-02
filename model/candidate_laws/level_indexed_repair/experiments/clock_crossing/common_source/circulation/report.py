"""Test the frozen dates and predict reports across the three registration pairs."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
V = run_path(str(HERE / "verify.py"))
F = run_path(str(HERE / "common_dates.py"))
SHA = "ffe11862c7df97b5de97d5b146ab68b1fafa7ba44e97810deb37daa347b19b62"
CODE = "BBBAAABBABABAABBAAAABABBBAAABBAB"
PAIRS = (4, 19), (10, 17), (26, 19)


def load():
    raw = lzma.decompress((HERE / "further.json.xz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    return json.loads(raw)


def train(data):
    opening = V["A"]["tape"](data)
    samples = []
    for trial, letter in zip((data["trials"][0], data["trials"][7]), "AB", strict=True):
        assert trial["code"][0] == letter
        words = V["A"]["tape"](trial)
        samples.append([w[len(o):end] for w, o, end in zip(words, opening, trial["cuts"][2],
                                                          strict=True)])
    return opening, samples


def switches(report, opening, sample):
    """Just one local column and the two pre-calibrated credit periods."""
    u, = set(report["pair"]) & F["FIRST"]
    j = report["pair"].index(u)
    v = report["pair"][1-j]
    credits = V["D"]["credits"]
    cu, cv = credits(opening[u]), credits(opening[v])
    du, dv = credits(sample[u]), credits(sample[v])
    col = report["columns"][j]
    steps = [col[i]-cv-k*dv for k, i in enumerate(range(cu, len(col), du))]
    return u, [int(step > 0) for step in steps]


def predict(data, opening, samples, tables, bits):
    """Reconstruct *all* two-reader reports from the bit at 4 and calibrated transfers.

    Process matched transmissions in any order respecting both endpoint books.
    A payment carries the payer's last reports, even across a block boundary.
    """
    sources = sorted({u for pair in PAIRS for u in pair})
    _, prior = V["R"]["columns"](data, opening)
    heard = [{v: row[-1][v] for v in sources} for row in prior]
    out = {(u, v): [row[v] for row in prior[u][1:]]
           for pair in PAIRS for u, v in (pair, pair[::-1])}
    targets = {v: [p for u, p in out if u == v] for v in sources}
    routes = []
    for trial, times in zip(samples, tables, strict=True):
        routes.append(sorted((t, u, data["graph"][u][c % 8])
                             for u, (word, dates) in enumerate(zip(trial, times, strict=True))
                             for c, t in zip(word, dates, strict=True) if c % 8 < 3))
    for bit in bits:
        for _, u, v in routes[bit]:
            if v == data["sink"]:
                continue
            for src in sources:
                heard[v][src] = max(heard[v][src], heard[u][src])
            if v in targets:
                heard[v][v] += 1
                for peer in targets[v]:
                    out[v, peer].append(heard[v][peer])
    return out


def series(data, record):
    opening, samples = train(data)
    assert record["opening"] == data["tape"]
    assert tuple(tuple(row["pair"]) for row in record["registers"]) == PAIRS
    bits = dict(switches(row, opening, samples[0]) for row in record["registers"])
    assert bits.keys() == F["FIRST"]
    raw = V["A"]["tape"](record)
    words = [w[len(o):] for w, o in zip(raw, opening, strict=True)]
    assert all(w.startswith(o) for w, o in zip(raw, opening, strict=True))
    assert sum(map(len, words)) == 206784
    assert all(bits[4] == b for b in bits.values())
    assert len(bits[4]) == 32
    flip = data["options"]["reverse_priority"]
    period = 1136 if flip else 1192
    count = 0
    for stretch in (0, 1, 2):
        tables, span = F["calibrate"](data, samples, stretch=stretch)
        assert span == period*(1+bool(stretch))
        # Each station receives only its own stream and its own calibrated row.
        rows = [F["apply"](u, w, tables, span, bits.get(u)) for u, w in enumerate(words)]
        F["audit"](data, words, rows)
        for u, first in ((4, 1), (17, 3), (26, 5)):
            assert [r[u][:2] for r in tables] == [[first, first+1], [first+16, first+17]]
        readings = [t for b, t in zip(words[19], rows[19], strict=True) if b % 8 >= 3]
        expected = [11, 49+period*int(stretch == 1), 163+period*int(stretch > 0)]
        for k in range(32):
            assert readings[93*k:93*k+3] == [t+k*span for t in expected]
        forecast = predict(data, opening, samples, tables, bits[4])
        for record_pair in record["registers"]:
            for u, v, actual in zip(record_pair["pair"], record_pair["pair"][::-1],
                                    record_pair["columns"], strict=True):
                assert actual == forecast[u, v]
                if not stretch:
                    count += len(actual)-V["D"]["credits"](opening[u])
    # Score the hidden choices and the controller's cut log last.
    assert "".join("AB"[x] for x in bits[4]) == record["code"] == CODE
    pieces = list(V["parts"](raw, record["cuts"], opening))
    assert len(pieces) == 3*len(CODE)
    prior = opening
    for k, bit in enumerate(bits[4]):
        prior = V["block"](data, prior, pieces[3*k:3*k+3], "AB"[bit])
        assert prior == samples[bit]
    return count


def check():
    total = sum(series(d, trial) for d, trial in zip(V["load"](), load(), strict=True))
    print("post-opening foreign credits", total)
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
