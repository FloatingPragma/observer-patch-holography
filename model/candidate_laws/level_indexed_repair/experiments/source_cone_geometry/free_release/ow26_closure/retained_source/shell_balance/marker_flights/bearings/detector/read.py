"""Decode the six calibrated apertures, held paid flights and independent radar shots."""

import gzip
import json
from math import asin, atan2, cos, degrees, radians, sin
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SHELL = HERE.parents[2]
flight = run_path(str(SHELL / "marker_flights/read.py"))["flight"]
EXTERIOR = SHELL / "wake/reporter/prepaid/exterior"
common = run_path(str(EXTERIOR / "read.py"))
ordered, quote = common["ordered_tickets"], common["quote"]


def prices(measured, homes, roster):
    return tuple(quote(measured, h, roster) for h in homes)


def read_radar(row, target, experiment, roster):
    p = 2
    local, _, marks = ordered(experiment["words"], roster)
    ray = next(t for t in local[p] if t[:2] == (p, target))
    assert marks[ray] == 8
    cut = experiment["cut"]
    assert ray in local[target][:cut] and not any(
        marks[t] & 16 for t in local[target][:cut]
    )
    assert all(marks[t] == 24 for t in local[target][cut:] if t[0] == target)
    echo = next((t for t in local[p] if t[:2] == (target, p) and marks[t] == 24), None)
    if not echo:
        return None

    def credit(h, t):
        return row["starts"][str(h)] + sum(
            k[1] == h for k in local[h][: local[h].index(t) + 1]
        )

    return (credit(p, ray), credit(p, echo), credit(target, echo) - credit(target, ray))


def main():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    roster = data["roster"]
    b, c = homes = data["homes"]
    ratio, area, angles = run_path(str(HERE / "screen_reference.py"))["check"](
        roster, homes
    )
    beta = radians(angles[0][30][0])
    tolerance = degrees(atan2(sin(beta), ratio - cos(beta)))
    assert 114.64 < degrees(beta) < 114.65 and angles[1][2] == (0, 0)
    assert 1.17557 < ratio < 1.17558 and 1.38196 < area < 1.38197
    assert 29.71 < tolerance < 29.72
    print(
        f"Equal-rate screening tolerance {tolerance:.6f} degrees. Holding B fixed requires at least {degrees(asin(sin(beta) / ratio)):.6f} degrees at C."
    )
    for name, row in data["rows"].items():
        initial = prices(row["before"], homes, roster)
        assert initial == {"B3": (1, 2), "C3": (2, 1), "blank": (2, 2)}[name]
        apertures = {}
        for h in homes:
            mapping = {}
            for src in roster[str(h)]["incoming"]:
                test = row["pilots"][str(src)]
                local, _, marks = ordered(test["words"], roster)
                first = next(t for t in local[h] if t[1] == h)
                assert first == (src, h, 1) and marks[first] == 16
                door = next(
                    word % 8 - 3
                    for word in bytes.fromhex(test["words"][str(h)])
                    if word % 8 >= 3
                )
                assert door not in mapping
                mapping[door] = src
            assert set(mapping) == set(range(3))
            apertures[h] = mapping
        for guide, phase in row["trials"].items():
            assert prices(phase["before"], homes, roster) == initial
            for key, test in phase["probes"].items():
                caller = int(key)
                shot = test["signal"]
                path = flight(caller, shot, roster, [])
                end = prices(test["after"], homes, roster)
                landmarks = []
                centre = []
                tag = 16
                for i, (u, v, mark) in enumerate(path, 1):
                    tag |= {b: 2, c: 4}.get(u, 0)
                    assert mark == tag
                    if v in homes:
                        landmarks.append((i, u, v, mark))
                    if v == 2:
                        centre.append((i, u))
                # Decode the prepared and held signals using each receiver's
                # own calibrated first receipt, independently of the path reconstruction.
                for h in homes:
                    words = bytes.fromhex(shot["words"].get(str(h), ""))
                    from_local = [
                        (apertures[h][w % 8 - 3], w // 8) for w in words if w % 8 >= 3
                    ]
                    assert from_local == [
                        (u, mark) for _, u, v, mark in landmarks if v == h
                    ]
                if name == "B3":
                    start, finish = (
                        (5, 41)
                        if (caller, guide) == (20, "23")
                        else (7, 43)
                        if caller == 20
                        else (8, 40)
                    )
                    assert landmarks == [
                        (start, 30, b, 16),
                        (finish, 2, c, 18),
                    ] and finish == len(path)
                    assert centre == [(start + 1, b), (finish - 1, 7)] and path[
                        start + 1
                    ][:2] == (2, 7)
                    assert end == (1, 1)
                    print(
                        name,
                        guide,
                        caller,
                        f"B {start}, centre {start + 1} and {finish - 1}, C {finish}.",
                    )
                elif caller == 20:
                    assert not landmarks and end == initial
                else:
                    assert len(landmarks) == 1 and landmarks[0][1:] == (30, b, 16)
                    assert end == (1, initial[1])
        results = {
            (h, n): read_radar(row, h, shots[n], roster)
            for h in homes
            for shots in [row["radar"][str(h)]]
            for n in ("0", "2", "3")
        }
        if name == "B3":
            assert results[b, "3"] == (1, 2, 0) and results[c, "3"] == (1, 3, 0)
            assert results[c, "2"] == (1, 3, 2) and results[c, "0"] is None
        else:
            assert results[b, "3"] == results[c, "3"] == (0, 2, 0)
        print(
            name,
            "centre radar (send credit, return credit, reflector receipt gap):",
            results[b, "3"],
            results[c, "3"],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
