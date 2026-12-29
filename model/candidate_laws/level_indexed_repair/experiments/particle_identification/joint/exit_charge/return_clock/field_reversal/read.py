"""Read signed task savings, actual transfers, independently surveyed faces and guide controls."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "read.py"))
CAL = RETURN["PRIOR"]
FIELD = runpy.run_path(str(HERE.parents[2] / "collective_field/read.py"))
tickets, face_value = (FIELD[k] for k in ("tickets", "face_value"))


def audit(data):
    ring, rim = data["ring"], data["rim"]
    sites, faces, roster = ring + rim, data["faces"], data["roster"]
    bonds = [
        edge for f, g in faces for edge in ((f[0], f[1]), (f[2], f[3]), (g[5], g[4]))
    ]
    endpoints = {u for pair in bonds for u in pair}
    watchers = set(sites).union(*(set(f + g) for f, g in faces))
    assert len(endpoints) == 12
    assert endpoints & set(sites) == {ring[2], ring[5], rim[2], rim[5]}
    q = dict(zip(sites, RETURN["effective_meter"](sites), strict=True))
    offset = {v: [0, 0, 0] for v in rim}
    for u in ring:
        sums = [0]
        for v in roster[str(u)][0]:
            sums.append(sums[-1] + q[u] - q[v])
        assert sums[-1] == 0
        offset[u] = sums[:3]
    expected = {
        f"{guide}/{mode}/{src}"
        for guide in ("out", "turn2", "turn5")
        for mode in (
            "off",
            "remote+",
            "remote-",
            *(("seam+", "seam-") if guide == "out" else ()),
        )
        for src in ("blank", 0, 3)
    }
    assert data["cases"].keys() == expected
    profiles, return_hit = {}, {}
    for key, row in data["cases"].items():
        guide, mode, source = key.split("/")
        i = None if source == "blank" else int(source)
        if i is not None:
            a, mid, tip = ring[i : i + 3]
        traffic, receipts = Counter(), Counter()

        def record(frame):
            actual = tickets(frame, roster)
            traffic.update(actual)
            for (_, v), n in actual.items():
                receipts[v] += n
            return actual

        def work(panel):
            return CAL["PRICES"](panel, roster, traffic, receipts)

        def faces_at(readings):
            hands = {u: h for u, (_, h) in readings.items()}
            return [
                [face_value(loop, hands, roster) for loop in pair] for pair in faces
            ]

        assert record(row["launch"]) == ({} if i is None else {(a, mid): 1})
        opening = work(row["opening"])
        assert opening.keys() == watchers
        assert all(
            opening[u][0]
            == int(u in (ring[0], ring[1], ring[3], ring[4]))
            + int(i is not None and u == mid)
            for u in watchers
        )
        strength = 0 if mode == "off" else (1 if mode.endswith("+") else -1)
        funds, paid = [], Counter()
        for j, (u, v) in enumerate(bonds):
            active = (
                mode.startswith("seam") if j % 3 == 0 else mode.startswith("remote")
            )
            if active:
                edge = (u, v) if strength == 1 else (v, u)
                funds += [edge[0]] * 2
                paid[edge] += 1
            else:
                funds += [u, v]
        assert Counter(funds) == Counter(row["funding"]) and len(funds) == 12
        assert record(row["field"]) == paid
        prepared = work(row["prepared"])
        assert prepared.keys() == watchers
        assert all(
            prepared[u][0] == opening[u][0] + int(u in endpoints) for u in watchers
        )
        for loops, before, after in zip(
            faces, faces_at(opening), faces_at(prepared), strict=True
        ):
            flux = [
                sum(paid[v, u] - paid[u, v] for u, v in zip(loop, loop[1:] + loop[:1]))
                for loop in loops
            ]
            assert (
                [f - b for f, b in zip(after, before, strict=True)]
                == flux
                == [-strength, strength]
            )

        readings = [opening, prepared]
        science = []
        for step in row["steps"]:
            science.append(record(step["books"]))
            readings.append(work(step["prices"]))
        assert len(science) == 2 and all(set(sites) <= v.keys() for v in readings)
        if i is None:
            assert science == [{}, {}]
        else:
            returns = mode == "seam+" or guide == f"turn{i + 2}"
            dst = mid if returns else rim[i + 2]
            assert science == [{(mid, tip): 1}, {(tip, dst): 1}]
            assert receipts[mid] == 1 + int(returns)
            assert receipts[tip] == 1 + int(mode == "seam-")
            return_hit[guide, mode, i] = int(returns)
        profiles[guide, mode, source] = readings

    for (guide, mode, i), returned in return_hit.items():
        mid, tip, outer = ring[i + 1], ring[i + 2], rim[i + 2]
        s = q[mid]
        for cut, (sci, blank) in enumerate(
            zip(
                profiles[guide, mode, str(i)],
                profiles[guide, mode, "blank"],
                strict=True,
            )
        ):
            charge, surplus = {}, {}
            for u in sites:
                n, h = sci[u]
                zero, door = blank[u]
                z = (n - zero) * q[u] + offset[u][h] - offset[u][door]
                if z:
                    charge[u] = z
                if n != zero:
                    surplus[u] = n - zero
            loc = (mid, mid, tip, mid if returned else outer)[cut]
            assert surplus == {loc: 1}
            assert charge == (
                {loc: s} if cut < 3 or returned else {tip: -2 * s, outer: 3 * s}
            )
    for src in ("blank", "0", "3"):
        for sign in ("+", "-"):
            near = profiles["out", "seam" + sign, src][1]
            far = profiles["out", "remote" + sign, src][1]
            assert faces_at(near) == faces_at(far)

    def sign_contrast(guide_a, mode_a, guide_b, mode_b):
        return [
            return_hit[guide_a, mode_a, i] - return_hit[guide_b, mode_b, i]
            for i in (0, 3)
        ]

    for guide in ("out", "turn2", "turn5"):
        assert sign_contrast(guide, "remote+", guide, "remote-") == [0, 0]
    assert sign_contrast("out", "seam+", "out", "seam-") == [1, 1]
    assert sign_contrast("turn2", "remote+", "turn5", "remote-") == [1, -1]
    print(
        "33 preparations: equal holdings, both face surveys and all signed release cuts verified."
    )
    print("Middle return contrast (+ field minus - field) on the two signed arms:")
    print(
        "tip seam (+1,+1); remote (0,0) for each fixed guide; correlated presets (+1,-1)."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit(RETURN["load"](HERE / "books.json.gz"))
