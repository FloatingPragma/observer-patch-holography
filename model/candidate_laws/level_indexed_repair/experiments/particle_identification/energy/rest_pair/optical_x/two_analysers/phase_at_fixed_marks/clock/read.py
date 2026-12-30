"""Read paid graduations at X and remove their distinct tickets to recover science."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
X, L, D = 32676889, 32676876, 32676894
GATE, PAUSE = 32676969, 32676874
TAPS = [32670739, 32676879, X]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def decode(name, chart, raw):
    u = int(name)
    for byte in bytes.fromhex(raw):
        ink, op = divmod(byte, 8)
        assert op < 6
        out = op < 3
        v = chart[name][0 if out else 1][op if out else op - 3]
        assert v is not None
        yield (u, v, ink, byte) if out else (v, u, ink, byte)


def one(row, charts, original, key):
    mode = key.split("/")[-1]
    cleaned = defaultdict(bytearray)
    x, marker_cuts = [], defaultdict(list)
    for part in ("start", "end"):
        paid, got = Counter(), Counter()
        for name, raw in row[part].items():
            u = int(name)
            for a, b, ink, byte in decode(name, charts, raw):
                expected = paid if u == a else got
                expected[a, b, ink] += 1
                if part == "end" and a == L:
                    assert b in TAPS and ink == 0
                    if u == b:
                        marker_cuts[b].append(byte)
                else:
                    cleaned[name].append(byte)
                if u == X:
                    assert u == b
                    x.append((a, ink))
        assert paid == got
    assert set(marker_cuts) == set(TAPS)
    assert all(len(t) == 10 for t in marker_cuts.values())
    begin = list(decode(str(GATE), charts, row["start"][str(GATE)]))
    assert len(begin) == 1 and begin[0][1] == GATE
    assert not row["start"].get(str(X))
    assert row["fuel"] in (30, 31) and len(row["retired"]) == 10
    for j, block in enumerate(row["retired"]):
        assert [u for u, ordinal, after in block] == TAPS
        for u, ordinal, after in block:
            assert after >= 0
            if u == X:
                # X's first local entry is one of the signed receipts above.
                assert x[ordinal - 1] == (L, 0) and x[:ordinal].count((L, 0)) == j + 1
    if mode == "park":
        assert str(GATE) not in row["end"]
        assert x == [(L, 0)] * 10 and row["x"]["marks"] == 0 and not row["x"]["pages"]
        assert row["x"]["stock"] == 0 and not row["custody"]
        return None
    assert set(a for a, _ in x) == {L, D}
    assert x.count((D, 15)) == 1 and len(x) == 11
    date = x.index((D, 15))
    assert x[:date] == [(L, 0)] * date and x[date + 1 :] == [(L, 0)] * (10 - date)
    assert dict((u, v.hex()) for u, v in cleaned.items()) == original["books"]
    final = row["x"]
    for field in ("pages", "door", "marks", "known", "stock"):
        assert final[field] == original["x"][field]
    assert final["stock"] == 1 and final["door"] == 0
    raw_x = list(decode(str(X), charts, final["words"]))
    assert [(a, ink) for a, b, ink, byte in raw_x] == x
    if mode == "hold":
        hold, release = row["custody"]
        assert (
            hold[0] == "hold"
            and release == ["release", hold[1] + 1, 2]
            and hold[2] == 1
        )
        paused = list(decode(str(PAUSE), charts, row["end"][str(PAUSE)]))
        assert len(paused) == 2 and paused[0][1] == PAUSE and paused[1][0] == PAUSE
    else:
        assert not row["custody"]
    return date


def main():
    data = load(HERE / "books.json.gz")
    reference = load(HERE.parent / "books.json.gz")
    for sense in ("1", "-1"):
        panel = data[sense]
        result = {}
        for key, row in panel["rows"].items():
            original_key, mode = key.rsplit("/", 1)
            result[key] = one(
                row, panel["charts"], reference[sense]["rows"][original_key], key
            )
        normal = [v for k, v in result.items() if k.endswith("/normal")]
        assert len(normal) == 16 and len(set(normal)) == 1
        date = normal[0]
        assert date == 6
        for filt, count in (("empty", 4), ("AB", 3), ("AC", 3), ("both", 1)):
            group = [
                r["x"]
                for k, r in panel["rows"].items()
                if k.startswith(filt + "/") and k.endswith("/normal")
            ]
            assert len(group) == 4 and len({r["words"] for r in group}) == 1
            assert len({json.dumps(r["pages"], sort_keys=True) for r in group}) == count
        assert (
            result["empty/2/early/hold"] == date + 1
            and result["empty/2/early/park"] is None
        )
        print(
            f"Circulation {sense}: all 16 marked arrivals follow graduation {date}.",
            f"Held arrival follows {date + 1}; parked control has ten ticks and no science.",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
