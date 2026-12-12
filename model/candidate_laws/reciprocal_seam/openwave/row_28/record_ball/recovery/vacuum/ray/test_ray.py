from fractions import Fraction as Q
import json

from . import read


def test_receipt():
    assert json.loads(json.dumps(read.audit())) == json.loads(
        (read.HERE / "record.json").read_bytes()
    )


def test_independent_updates():
    chart = json.loads((read.marker.FIELD / "manifest.json").read_bytes())
    edges = [
        tuple(map(int, row[:2]))
        for row in chart["chart_edges_and_initial_outward_thirds"]
    ]
    faces = []
    for loop in chart["declared_faces_by_offset"]:
        face = {}
        for a, b in zip(loop, loop[1:] + loop[:1], strict=True):
            x, y = int(a), int(b)
            face[edges.index(tuple(sorted((x, y))))] = 1 if x < y else -1
        faces.append(face)
    for h2 in [Q(1, 9), Q(1, 16), Q(0)]:
        for launch in [-3, 3]:
            old = [0] * len(edges)
            old[71] = launch
            history = [old, old]
            for _ in range(3):
                prev, now = history[-2:]
                nxt = [2 * x - y for x, y in zip(now, prev, strict=True)]
                for face in faces:
                    amplitude = sum(w * now[e] for e, w in face.items())
                    for e, w in face.items():
                        nxt[e] -= w * amplitude * h2
                history.append(nxt)
            assert history[3][51] == launch * h2**2
            assert history[4][1] == -launch * h2**3
            if h2:
                assert -history[4][1] / history[3][51] == h2


def test_label_dependence():
    source = {0: 0, 1: 0, 2: 1, 3: 1}
    flags = ({2}, {3})
    assert read.block(source, flags)[2]["odd"] == "0"
    assert read.block({i: 1 - a for i, a in source.items()}, flags)[2]["odd"] == "0"
    # One false assertion of transfer and the same total flagged fraction.
    assert read.block(source, ({0}, {3}))[2]["odd"] == "1/16"


def test_later_information_alone():
    # Far can distinguish the interference and the source with its two counts.
    for x in (0, 1):
        for y in (0, 1):
            early, late = -Q(y, 27), Q(x - 34 * y, 243)
            assert 243 * late - 918 * early == x
