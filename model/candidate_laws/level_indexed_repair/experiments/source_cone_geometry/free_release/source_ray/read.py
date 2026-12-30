"""Reconstruct passive receiver images and the independently purchased aperture ranges."""

from collections import defaultdict
from itertools import combinations
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "source_motion/read.py"))
CAL = run_path(str(M["SOURCE"].parents[1] / "read.py"))["calibration"]
ARMS = ("C3", "blank", "direct")


def path(h, words, chart):
    loss = sum(
        1 if w % 8 < 3 else -1 for raw in words.values() for w in bytes.fromhex(raw)
    )
    return M["flight"](h, words, chart, loss)


def certify_column(words, chart):
    """Verify every recorded survey transfer, including sites outside the seven buyers."""
    ends = [defaultdict(list), defaultdict(list)]
    drains = 0
    for s, page in words.items():
        u = int(s)
        for word in bytes.fromhex(page):
            tag, op = divmod(word, 8)
            assert op < 6
            incoming = op >= 3
            v = chart[s]["incoming" if incoming else "doors"][op % 3]
            if v is None:
                assert not incoming
                drains += 1
                continue
            ends[incoming][(v, u) if incoming else (u, v)].append(tag)
    assert ends[0] == ends[1]
    return drains


def ruler(survey, chart, forks, c, transparent, width):
    local = survey["local"]
    sliced = {}
    for n, cols in survey["columns"].items():
        sliced[n] = {}
        drains = 0
        for h, whole in cols.items():
            drains += certify_column(whole, chart)
            sliced[n][h] = {u: whole.get(u, "") for u in local}
        assert drains == (
            (11 if transparent else 2) if width == "14" and n == "192" else 0
        )
    work = CAL(
        {"local": local, "columns": sliced, "blank": dict.fromkeys(local, "")},
        survey["buyers"],
        chart,
    )
    for y, (formed, blank) in forks.items():
        for n, sq in sorted(work.items()):
            uf = sq[y, formed]
            ub = sq[y, blank]
            gap = sq[formed, blank]
            # Positive Gram pivots of the real Euclidean tetrahedron based at the fork.
            a, b, g = uf, ub, sq[y, c]
            e = (a + b - gap) / 2
            f = (a + g - sq[c, formed]) / 2
            k = (b + g - sq[c, blank]) / 2
            assert (
                a > 0
                and a * b > e**2
                and a * b * g + 2 * e * f * k > a * k * k + b * f * f + g * e * e
            )
            signed = f - k
            assert (signed > 0) == (y % 10**6 == 788058)
            angle = degrees(acos(float(e) / sqrt(float(a * b))))
            if transparent:
                assert 74 < angle < 76
                if n == 96:
                    assert gap * 288 == 283
                    assert 2 * signed * (288 if y % 10**6 == 788051 else 32) == (
                        -157 if y % 10**6 == 788051 else 9
                    )
            print(
                y % 10**6,
                n,
                "squared gap",
                gap,
                "work chord degrees",
                round(angle, 4),
                "sourceward projection",
                round(float(signed) / sqrt(float(g)), 6),
            )


def audit(panel, training, transparent, width):
    chart = panel["roster"]
    b, c = panel["sources"]
    ts = panel["trials"]
    assert [b, c] == training["sources"]
    training_homes = set(map(int, training["arms"]["C3"]["shots"]))
    prior = set(map(int, ts["C3"]["formation"]))

    def addr(short):
        (u,) = [int(s) for s in training["roster"] if int(s) % 10**6 == short]
        return u

    forks = {
        addr(788058): (addr(788063), addr(788053)),
        addr(788051): (addr(788054), addr(788060)),
    }
    region = set(forks)
    for _ in range(5):
        region |= {v for u in region for v in chart[str(u)]["doors"] if v is not None}
    emitters = region - {b, c} - prior - training_homes
    assert len(emitters) == 35
    arms = {a: ts[a]["continuation"] for a in ARMS}
    expected_stops = {a: set() for a in ARMS}
    for a, t in arms.items():
        assert ts[a]["formation"] == training["arms"][a]["formation"]
        assert ts[a]["opening_bids"] == training["arms"][a]["bids"]
        assert [len(v) - 1 for v in ts[a]["opening_bids"]] == [
            2,
            2 if a == "blank" else 1,
        ]
        assert set(map(int, t["rays"])) == emitters
        if transparent:
            assert t["loaded_bids"] == ts[a]["opening_bids"]
            assert set(map(int, t["loading_offers"])) == emitters
            for loc, offers in t["loading_offers"].items():
                assert len(offers) in (1, 2) and all(not v for v in offers[:-1])
                assert len(path(int(loc), offers[-1], chart)) == 2
            assert sum(len(x) == 2 for x in t["loading_offers"].values()) == 20
        for y, pixels in forks.items():
            assert path(y, t["bids_at_fork"][str(y)], chart) == [
                y,
                pixels[int(a != "C3")],
            ]

    pixel_hits = defaultdict(set)
    paid = changed = 0
    images = defaultdict(list)
    matched = defaultdict(list)
    for h in sorted(emitters):
        trips = [path(h, arms[a]["rays"][str(h)], chart) for a in ARMS]
        assert (
            all(None not in p for p in trips)
            and trips[0][:2] == trips[1][:2] == trips[2][:2]
        )
        paid += len(trips[0]) > 1
        changed += trips[0] != trips[1]
        attendees = []
        for p in trips:
            first = {}
            for u, v in zip(p, p[1:]):
                if v in (b, c):
                    break
                first.setdefault(v, u)
            attendees.append(first)
        for v in (
            attendees[0].keys() & attendees[1].keys() & attendees[2].keys()
        ) - prior:
            incoming = tuple(f[v] for f in attendees)
            assert len(set(incoming)) == 1
            images[v].append((h, incoming[0]))
        for y, pixels in forks.items():
            at = []
            for a, p in zip(ARMS, trips, strict=True):
                for v in p[1:]:
                    if v in (b, c):
                        break
                    if v in pixels:
                        pixel_hits[a, y].add((h % 10**6, v % 10**6))
                        break
                i = next((i for i, v in enumerate(p) if v in {b, c, y, *pixels}), None)
                if i is None or p[i] != y or i + 1 >= len(p) or p[i + 1] not in pixels:
                    continue
                key = f"{h}/{y}"
                expected_stops[a].add(key)
                gate = arms[a]["detections"][key]
                assert path(h, gate["words"], chart) == p[: i + 2]
                assert gate["bids"] == ts[a]["opening_bids"]
                assert p[i + 1] == pixels[int(a != "C3")]
                at.append(p[: i + 1])
            if len(at) == 3 and at[0] == at[1] == at[2]:
                matched[y].append(h)
    assert all(expected_stops[a] == set(arms[a]["detections"]) for a in ARMS)
    pairs = [(x, y) for alt in images.values() for x, y in combinations(alt, 2)]
    nsites = sum(len({g for _, g in alt}) > 1 for alt in images.values())
    stats = (
        paid,
        changed,
        len(images),
        sum(map(len, images.values())),
        len(pairs),
        sum(u[1] != v[1] for u, v in pairs),
        nsites,
    )
    assert stats == (
        (35, 4, 57, 178, 283, 21, 7) if transparent else (15, 0, 31, 72, 59, 2, 2)
    )
    assert {y % 10**6: [h % 10**6 for h in emit] for y, emit in matched.items()} == (
        {788058: [788132], 788051: [8, 15]} if transparent else {}
    )
    for arm in ARMS:
        hits = [sorted(pixel_hits[arm, y]) for y in forks]
        assert (
            tuple(map(len, hits)) == ((3, 4) if arm == "C3" else (1, 3))
            if transparent
            else not any(hits)
        )
        print(arm, "all pre-source first pixel detections", hits)
    print(
        "Paid, changed, receivers, shared first arrivals, source pairs, distinct directions, resolving sites:",
        stats,
    )
    ruler(arms["blank"]["survey"], chart, forks, c, transparent, width)


def main():
    training = M["load"](M["HERE"] / "books.json.gz")
    for label in ("books", "transparent"):
        raw = M["load"](HERE / (label + ".json.gz"))
        assert set(raw) == {"14", "18"}
        narrow, wide = (raw[w]["trials"] for w in ("14", "18"))
        for arm in ARMS:
            for key in narrow[arm]:
                if key != "continuation":
                    assert narrow[arm][key] == wide[arm][key]
            for key, data in narrow[arm]["continuation"].items():
                other = wide[arm]["continuation"][key]
                if key != "survey":
                    assert data == other
                    continue
                assert (
                    data["local"] == other["local"]
                    and data["buyers"] == other["buyers"]
                )
                for n, columns in data["columns"].items():
                    for h, words in columns.items():
                        alt = other["columns"][n][h]
                        if n != "192":
                            assert words == alt
                        assert all(
                            words.get(u, "") == alt.get(u, "") for u in data["local"]
                        )
        for w in ("14", "18"):
            audit(raw[w], training[w], label == "transparent", w)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
