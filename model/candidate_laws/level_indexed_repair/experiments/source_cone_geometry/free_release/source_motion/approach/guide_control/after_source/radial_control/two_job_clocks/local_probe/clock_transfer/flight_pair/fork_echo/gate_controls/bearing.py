"""Read Y's actual first reply and independently price the three directions."""

from fractions import Fraction as Q
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
calibrate = run_path(str(HERE.parent / "range_read.py"))["calibrate"]


def cos_squared(dist, y, a, b):
    dot = (dist[y, a] + dist[y, b] - dist[a, b]) / 2
    result = dot * dot / (dist[y, a] * dist[y, b])
    assert dot > 0 and 0 < result < 1
    return result


def uncertainty_check(dist, y, a, b):
    # Each purchased length may independently err by one percent, hence
    # these multipliers on squared lengths. Bound the angle's cosine.
    low, high = Q(99, 100) ** 2, Q(101, 100) ** 2
    side, other, base = dist[y, a], dist[y, b], dist[a, b]
    numerator = high * (side + other) - low * base
    assert 0 < numerator and numerator**2 < Q(3, 10) ** 2 * 4 * low**2 * side * other
    # A common cosine of 1/4 is also possible across all three pairs at
    # once. Keep the three radial lengths; vary each opposite side alone.
    lower = side + other - high * base
    upper = side + other - low * base
    assert upper > 0 and max(0, lower) ** 2 < side * other / 4 < upper**2


def main():
    base = R["LOAD"](HERE.parent.parent / "books.json.gz")["14"]
    seen = {}
    for gate in (21, 39):
        packed = R["LOAD"](HERE / "14-both-21.json.gz") if gate == 21 else None
        original = R["LOAD"](HERE.parent / "14-both-39.json.gz") if gate == 39 else None
        panel = R["LOAD"](HERE / f"ports-{gate}.json.gz")
        assert len(panel) == 32
        for key, data in panel.items():
            guide, occ, pattern, path = key.split("/")
            sample = base["trials"][guide][occ]
            book = sample["runs"][pattern + "/" + path]
            _, p, y, f, o = sample["members"]
            assert data["members"] == [y, f, o, p]
            table = R["ECHO"]["FLIGHT"]["ledger"](book, base["roster"])
            _, _, paired, issues = table
            labelled = (
                R["restore"](book["words"], packed[key]) if packed else original[key]
            )
            pages = {
                int(h): bytes.fromhex(book["prior"][h] + words)
                for h, words in labelled.items()
            }

            def word(t):
                return pages[t[0]][t[1] - 1]

            send = next(t for t in issues[o] if word(t) & 128 and paired[t][0] == y)
            first = next(t for t in issues[y] if word(t) & 128)
            assert paired[send] < first and first[1] == data["issue"]
            dest = paired[first][0]
            assert dest in (p, f, o)
            assert data["local"][str(y)][1:] == data["cut"]
            end = sum(data["cut"])
            assert first[1] <= end <= len(pages[y])
            assert all(w % 8 < 3 for w in pages[y][first[1] : end])
            angles = calibrate(data, data["members"], base["roster"])
            for dose, distances in angles.items():
                c_of = cos_squared(distances, y, o, f)
                c_fp = cos_squared(distances, y, f, p)
                if key in ("ring/0/222/long", "ring/1/222/long"):
                    uncertainty_check(distances, y, o, f)
                    uncertainty_check(distances, y, f, p)
                    uncertainty_check(distances, y, p, o)
                seen[key, gate, dose] = (
                    word(send),
                    word(paired[send]),
                    dest,
                    c_of,
                    c_fp,
                    distances[y, o],
                )
    for occ, incoming, expected in (
        ("0", (186, 189), ("F", "O")),
        ("1", (250, 253), ("P", "F")),
    ):
        s = base["trials"]["ring"][occ]
        _, p, y, f, o = s["members"]
        key = f"ring/{occ}/222/long"
        labels = {f: "F", p: "P", o: "O"}
        for dose in (96, 192):
            for j, gate in enumerate((21, 39)):
                issued, received, door, c_of, c_fp, r2 = seen[key, gate, dose]
                assert (issued, received) == incoming and labels[door] == expected[j]
                print(
                    occ,
                    gate,
                    dose,
                    labels[door],
                    "OF / FP",
                    *(round(degrees(acos(sqrt(c))), 5) for c in (c_of, c_fp)),
                    "YO²",
                    r2,
                )
    return seen


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
