"""Verify the purchased local work along the unique continuing target history."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ROUND = HERE.parent / "equal_impulse/round_trip"
FLIGHT = run_path(str(ROUND / "read.py"))
RULER = run_path(str(ROUND.parent / "incoming/common_ruler/read.py"))


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def bilateral(pages, roster):
    paid, got = Counter(), Counter()
    local = {}
    for addr, raw in pages.items():
        u = int(addr)
        entries = []
        for word in bytes.fromhex(raw):
            assert word < 6
            v = roster[addr][int(word >= 3)][word % 3]
            assert v is not None
            if word < 3:
                paid[u, v] += 1
            else:
                got[v, u] += 1
            entries.append((word < 3, v))
        local[u] = entries
    assert paid == got
    return local


def assay(trial, u, charts):
    funding, raw = trial
    written = bilateral(raw, charts)
    doors = [b for a, b in written[u] if a]
    assert len(doors) == 3 and len(set(doors)) == 3 and len(written[u]) == 3
    near = charts[str(u)][0]
    first = near.index(doors[0])
    assert doors == [near[(first + i) % 3] for i in range(3)]
    assert all(written[v] == [(False, u)] for v in doors)
    assert set(written) == {u, *doors} and len(funding) == 3
    return sum(funding)


def check():
    data = load(HERE / "books.json.gz")
    rosters = load(HERE / "doors.json.gz")
    old = load(ROUND / "books.json.gz")
    rulers = load(ROUND / "ruler.json.gz")
    assert set(data) == {
        f"0/{n}/{m}/long/{i}"
        for i in (0, 1)
        for n in (2, 3)
        for m in ("hit", "local", "preset", "solo")
    }
    assert set(data) == set(rosters)
    controls = set()
    prices = set()
    chords = {}
    for key, shot in data.items():
        rows = shot["rows"]
        charts = rosters[key]
        archive = old[key]
        _, n, m, clock, priority = key.split("/")
        events, possible = FLIGHT["histories"](archive, m, clock)
        (variant,) = possible
        target = variant["target"]
        a = target[0]
        assert len(rows) == len(target) - 1
        assert target[-1] == (archive["trap"] if m == "solo" else archive["inner"][3])
        if m != "solo":
            outer = variant["outer"]
            assert events[a] == [
                ("out", outer[1]),
                ("out", target[1]),
                ("in", target[-3]),
                ("out", target[-1]),
                ("in", outer[-2]),
            ]
        receiver = target[-1]
        assert receiver not in bilateral(shot["after"], charts)
        values = tuple(assay(v, receiver, charts) for v in shot["controls"])
        assert values == (3, 2, 1)
        assert all(v[1] == shot["controls"][0][1] for v in shot["controls"])
        controls.add(values)

        for i, ((u, v), r) in enumerate(
            zip(zip(target, target[1:]), rows, strict=True)
        ):
            assert r["edge"] == [u, v]
            (word,) = bytes.fromhex(r["ticket"])
            assert 3 <= word <= 5 and charts[str(v)][1][word - 3] == u
            assert r["old"][1] == r["new"][1]
            old_cost, new_cost = [
                assay(r[panel], v, charts) for panel in ("old", "new")
            ]
            assert (old_cost, new_cost) == ((4, 3) if i + 1 == len(rows) else (3, 2))
            assert old_cost - new_cost == values[0] - values[1]
            prices.add((old_cost, new_cost))
        if m in ("hit", "local") and priority == "0":
            for stage in ("open", "return"):
                row = rulers[key + "/" + stage]
                coords, green = RULER["responses"](row)
                near, far = archive["path"][0], archive["path"][-1]

                def chord(mat):
                    return (
                        mat[near, near]
                        + mat[far, far]
                        - mat[near, far]
                        - mat[far, near]
                    )

                expected = Q(39, 55) if n == "2" else Q(7, 9)
                assert chord(green) == expected and abs(chord(coords) - expected) < Q(
                    1, 900
                )
                chords[n] = chord(green)
    replay = json.loads((HERE / "replay.json").read_text())
    assert replay["id"] == "clocked-target-work" and replay["rows"] == [
        "OW-03",
        "OW-30",
    ]
    values = [[v["value"] for v in f["values"]] for f in replay["frames"]]
    assert all((HERE / f["evidence"]).is_file() for f in replay["frames"])

    def joined(row):
        return " / ".join(map(str, row))

    assert values[0] == [joined(next(iter(controls)))]
    assert values[1] == [joined(k) for k in sorted(prices)] + [
        joined((sum(len(s["rows"]) for s in data.values()), len(data)))
    ]
    assert values[2] == [joined((4 * chords["2"], 4 * chords["3"]))]
    print(
        f"{len(data)} closed streams, {sum(len(s['rows']) for s in data.values())} individually priced receipts; capture bids {controls.pop()}."
    )
    return data


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
