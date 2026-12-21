"""Cross-check observer 7's inference on 4's tape, without using file order."""

from fractions import Fraction as F
import gzip
import json
from pathlib import Path

FILE = Path(__file__).with_name("free.json.gz")


def tick(row, i):
    return row[6][row[4].index(i)]


def measure(rows):
    # Only these two local tapes are needed.
    def tape(i):
        return sorted((r for r in rows if i in r[4]), key=lambda r: r[5][r[4].index(i)])

    local = tape(7)
    (start,) = [
        r for r in local if r[0] == "carry" and r[4] == [4, 7] and r[-1] == "odd"
    ]
    end = next(
        (r for r in local if r[:3] == ["free", "face", 10] and r[-1] != "waiting"), None
    )
    if end is None or end[-1] != "stable":
        return None
    witness = tape(4)
    (middle,) = [
        r
        for r in witness
        if r[:3] == ["free", "face", 0]
        and r[-1] == "released"
        and tick(start, 4) < tick(r, 4) < tick(end, 4)
    ]
    dt = [
        tick(middle, 4) - tick(start, 4),
        tick(end, 4) - tick(middle, 4),
        tick(end, 7) - tick(start, 7),
    ]
    assert min(dt) > 0
    return dt


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    records = []
    for i, rows in enumerate(json.loads(gzip.decompress(FILE.read_bytes()))):
        spans = measure(rows[::-1])
        if spans is not None:
            records.append(dict(index=i, spans=spans))
    assert len(records) == 41 and sum(x["spans"][2] for x in records) == 246
    # Minimise worst timestamp error over positive rates z by setting w=1/(1+z).
    # For each span pair (a,b) the doubled error is |w(a+b)-b|.
    pairs = [(i + j, k) for i, j, k in (r["spans"] for r in records)]
    lines = {(s * (a + b), -s * b) for s in (-1, 1) for a, b in pairs}
    vertices = {F(y0 - y1, m1 - m0) for m0, y0 in lines for m1, y1 in lines if m0 != m1}
    error, w = min(
        (max(abs((a + b) * x - b) for a, b in pairs) / 2, x)
        for x in vertices
        if 0 < x < 1
    )
    rate = 1 / w - 1
    assert error > F(1, 2)
    # A pair of witnesses also forces the lower bound for all positive rates.
    active = [(m, y) for m, y in lines if m * w + y == 2 * error]
    assert min(m for m, _ in active) < 0 < max(m for m, _ in active)
    return dict(
        error=str(error),
        rate=str(rate),
        tight=[
            r
            for r, (a, b) in zip(records, pairs, strict=True)
            if abs(w * (a + b) - b) == 2 * error
        ],
        records=records,
    )


def verify():
    data = collect()
    assert data == json.loads(Path(__file__).with_suffix(".json").read_text())
    return data


if __name__ == "__main__":
    path = Path(__file__).with_suffix(".json")
    if not path.exists():
        raise FileNotFoundError(path)
    print({k: v for k, v in verify().items() if k != "records"})
