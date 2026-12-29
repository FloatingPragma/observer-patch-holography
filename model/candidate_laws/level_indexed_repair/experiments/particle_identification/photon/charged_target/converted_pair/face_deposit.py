"""Match paid optical face probes, a local six-station face, and the joined signed meter."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OPT = run_path(str(HERE.parent / "read.py"))
REC = run_path(str(HERE.parent / "recoil_spectrum/read.py"))
JOIN = run_path(str(HERE / "joined_read.py"))
load, peers = OPT["load"], OPT["neighbours"]
B, T, D, N, Z, C = (JOIN[x] for x in ("B", "T", "D", "N", "Z", "C"))
LOCAL = (T, B, D, N, Z, C)


def flow(path):
    """Counts on undirected physical bonds with one fixed sign convention."""
    counts = Counter()
    for u, v in zip(path, path[1:]):
        bond = min(u, v), max(u, v)
        counts[bond] += 1 if u < v else -1
    return {bond: n for bond, n in counts.items() if n}


def face_change(face, counts):
    return -sum(
        (1 if u < v else -1) * counts.get((min(u, v), max(u, v)), 0)
        for u, v in zip(face, face[1:] + face[:1])
    )


def priced_face(panel):
    value = 0
    for j, u in enumerate(LOCAL):
        left = peers(u).index(LOCAL[j - 1])
        right = peers(u).index(LOCAL[(j + 1) % len(LOCAL)])
        assert (right - left) % 3 == 1
        door = panel[u][1]
        value += int(left < door) - int(right < door)
    return value


def check():
    faces = load(HERE.parent.parent / "field_release/books.json.gz")["faces"]
    held = load(HERE.parent / "held.json.gz")[str(B)]
    apertures = load(HERE / "paired_star.json.gz")
    weights = JOIN["verify"](load(HERE / "joined.json.gz"))
    JOIN["optical"](apertures, weights)
    curves = {}
    for turn, lit in ((1, (-2, 2)), (-1, (4, 1))):
        downstream = {}
        for case in ("flight", "last", "miss", "blank", "bypass", "capture"):
            # Sign 0 opens T back to B. The remote archive ends there; the star
            # archive keeps the same contacts and continues through D and N.
            remote_arm = {
                "last": "direct",
                "bypass": "flight",
                "capture": "flight",
            }.get(case, case)
            arm = held["trials"][f"{turn}/0/{remote_arm}"]
            empty = held["trials"][f"{turn}/0/blank"]
            row = apertures["trials"][f"{turn}/{case}"]

            def optical_probe(panel):
                return OPT["panel"](panel, held["reporters"], faces, {})[0]

            remote_zero = optical_probe(empty["panel"])
            measured = tuple(
                x - y for x, y in zip(optical_probe(arm["panel"]), remote_zero)
            )
            launch = B if case == "last" else None if case == "blank" else 1940
            assert row["start"] == launch
            remote_path = (
                OPT["path_of"](arm["science"], launch) if arm["science"] else []
            )
            routes = {
                name: REC["decode_prefix"](raw, launch)
                for name, raw in row["prefixes"].items()
            }
            assert row["books"] == row["prefixes"]["final"] and routes["base"] == []
            if case in ("flight", "last", "capture"):
                assert routes["back_B"] == remote_path
                assert routes["at_T"] == remote_path[:-1] and remote_path[-3:] == [
                    B,
                    T,
                    B,
                ]
                assert optical_probe(arm["inlet"]) == optical_probe(arm["panel"])
            elif case == "bypass":
                assert remote_path[:-2] == routes["entry"]
            else:
                assert remote_path == routes["final"]
            base = JOIN["J"]["price_panel"](row["prices"]["base"])
            values = {}
            for cut, path in routes.items():
                counts = flow(path)
                far = tuple(face_change(face, counts) for face in faces)
                expect = (0, 0) if cut == "base" or case in ("last", "blank") else lit
                assert far == expect
                if cut == "final":
                    assert measured == far
                panel = JOIN["J"]["price_panel"](row["prices"][cut])
                local = priced_face(panel)
                assert local - priced_face(base) == face_change(LOCAL, counts)
                dt, dd = (
                    JOIN["value"](u, panel[u], weights)
                    - JOIN["value"](u, base[u], weights)
                    for u in (T, D)
                )
                assert (dt, dd) == (int(T in path), -int(D in path))
                values[cut] = (local, dt, dd, panel)
            curves[turn, case] = {k: v[:3] for k, v in values.items()}
            downstream[case] = routes
            if case == "flight":
                assert values["entry"][0] == 3
                assert values["back_B"][3][B][0] == values["entry"][3][B][0] == 2
                assert all(
                    values["entry"][3][u][0] == values["back_B"][3][u][0] for u in base
                )
                assert flow(routes["entry"]) == flow(routes["back_B"])
                assert routes["back_B"] == routes["entry"] + [T, B]
                assert [
                    values[k][:3] for k in ("entry", "at_T", "back_B", "at_D", "final")
                ] == [(3, 0, 0), (4, 1, 0), (3, 1, 0), (2, 1, -1), (1, 1, -1)]
                assert [
                    (values[k][3][D][0], values[k][3][N][0]) for k in ("at_D", "final")
                ] == [(2, 0), (1, 1)]
        normal, bypass = (downstream[c]["final"] for c in ("flight", "bypass"))
        tail = normal.index(T)
        assert normal[tail - 1 : tail + 3] == [B, T, B, D]
        assert normal[:tail] + normal[tail + 2 :] == bypass
        assert flow(normal) == flow(bypass) and normal[-1] == bypass[-1] == N
        assert curves[turn, "bypass"]["base"] == (4, 0, 0)
        assert curves[turn, "bypass"]["final"] == (2, 0, -1)
        for cut in ("at_T", "back_B", "at_D", "final"):
            assert curves[turn, "flight"][cut] == curves[turn, "last"][cut]
    print(
        "Both optical turns, six settings: upstream face changes (−2,+2) or (+4,+1) survive shuttering; local replacement gives (0,0) and both signed deposits."
    )
    print(
        "Paid downstream face reads 3,4,3,2,1 as the flight reaches B,T,B,D,N. All integrated edge currents and holdings agree before and after B→T→B, but T gains +1."
    )
    print(
        "At final capture, original and bypass have identical net flow on every edge and their surplus at N. The two signed readings are (+1,−1) and (0,−1)."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
