"""Independently compare paid face calibrations, bilateral seam flow and pilot clocks."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SEAM = (2038, 2037)


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def tickets(entries, rosters):
    send, receive = Counter(), Counter()
    for key, raw in entries.items():
        doors = rosters[key]
        for w in bytes.fromhex(raw):
            assert 0 <= w < 6
            if w < 3:
                send[int(key), doors[w]] += 1
            else:
                receive[sorted(doors)[w - 3], int(key)] += 1
    assert send == receive
    return send


def face_read(face, cut, r):
    total = 0
    for j, u in enumerate(face):
        arriving = r[str(u)].index(face[j - 1])
        leaving = r[str(u)].index(face[(j + 1) % len(face)])
        assert (leaving - arriving) % 3 == 1
        # The probe forks each target independently. The first paid outgoing word
        # fixes its ready side before any action of the assay there.
        report = cut["doorReports"][str(u)]
        paid = tickets(report, r)
        side = next(w for w in bytes.fromhex(report[str(u)]) if w < 3)
        assert paid[u, r[str(u)][side]] >= 1
        total -= int(leaving < side) - int(arriving < side)
    return total


def circulation(face, paid):
    return sum(paid[u, v] - paid[v, u] for u, v in zip(face, face[1:] + face[:1]))


def main():
    data = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "angular_aperture/work/books.json.gz")
    rosters, faces, runs = (data[k] for k in ("rosters", "faces", "runs"))
    sh = (faces[0][1], faces[0][2])
    assert sh == SEAM and tuple(faces[1][:2]) == sh[::-1]
    assert set(faces[0]) & set(faces[1]) == set(SEAM)
    response = {}
    for turn, expected in ((1, (-2, 2)), (-1, (4, 1))):
        blank = runs[f"{turn}/blank"][0]
        baseline = tuple(face_read(f, blank, rosters) for f in faces)
        for arm in ("blank", "flight", "local"):
            cuts = runs[f"{turn}/{arm}"]
            source = tickets(cuts[0]["history"], rosters)
            if arm == "flight":
                archived = prior["cases"][f"flight/2/{turn}/2/0"]["capture"]
                assert cuts[0]["history"] == archived
                assert source[1940, 2035] == source[417, 160] == 1
            else:
                assert source == (
                    Counter({(417, 160): 1}) if arm == "local" else Counter()
                )
            last = source
            seam_flows = []
            for n, cut in enumerate(cuts):
                active = tickets(cut["history"], rosters)
                if n:
                    assert active >= last
                    delta = active - last
                    payer = (1619, 2009)[n - 1]
                    assert delta == {(payer, 1996): 1}
                    raw = bytes.fromhex(cut["history"]["1996"])
                    assert (
                        len(raw) == n and sorted(rosters["1996"])[raw[-1] - 3] == payer
                    )
                    seam_flows.append(delta[SEAM] - delta[SEAM[::-1]])
                measured = tuple(
                    face_read(f, cut, rosters) - b for f, b in zip(faces, baseline)
                )
                integrated = tuple(circulation(f, active) for f in faces)
                assert measured == tuple(-c for c in integrated)
                assert measured == (expected if arm == "flight" else (0, 0))
                last = active
            assert seam_flows == [0, 0]
            if arm == "flight":
                response[turn] = (measured[0], -measured[1])
                print(
                    f"Turn {turn:+}: measured changes {expected}, blank {baseline}, "
                    f"two paid-clock seam flows {seam_flows}, "
                    f"Ampère face contrast {expected[0] - expected[1]:+}."
                )
    a, b = response[1]
    c, d = response[-1]
    assert a * d - b * c == 10
    print(
        "180 independent first-door probes, 18 cuts, both source histories and all paired payments checked."
    )


if __name__ == "__main__":
    main()
