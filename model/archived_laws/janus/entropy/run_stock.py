"""Collect complete Janus settlements. Only public receipts enter the reading."""

import json
from itertools import product
import sys

from .. import law, network

ROOT = law.RECORDS / "entropy"
ARMS = ("00", "11", "12", "21", "22")


def run(arm, views=None):
    if not __debug__ or arm not in ARMS:
        raise ValueError("Use assertions and a registered pair of openings")
    start = list(law.opening(20, 321))
    peers = network.levels()[0][0].across.tolist()
    assert peers[0][0] == 1
    slot = peers[1].index(0)
    words = []
    for u, v, z in product(range(12), repeat=3):
        start[0] = (int(arm[0]), ((1, u), *start[0][1][1:]))
        start[1] = (int(arm[1]), ((1, v), (0, z), start[1][1][2]))
        _, books, _, clocks = law.run(0, tuple(start), order=2)
        assert clocks[1][3] == 4 and clocks[19][-1] == 9 and len(books[19][-1]) == 20
        own, inbox = books[1][0][1]
        assert len(inbox[slot]) == 1
        triple = inbox[slot] + own[:2]
        later = books[19][-1]
        assert triple == later[0][0][:1] + later[1][0][:2]
        assert all(row[-1][1] == (own, inbox) for row in books)
        assert tuple(p.q for p in triple) == (1, 1, 0)
        assert all(p.w == p.x * p.y and abs(p.x) == abs(p.y) == 1 for p in triple)
        words.append(
            "".join("+" if s == 1 else "-" for p in triple for s in (p.x, p.y, p.w))
        )
        if views is not None:
            # Verify every delivered collection for all trials with the same three replies.
            assert views.setdefault(words[-1], books) == books
    return dict(
        arm=arm,
        seed=321,
        screen=20,
        order=2,
        readers=[[1, 4], [19, 9]],
        requests=[1, 1, 0],
        slots=[[0, 1], [1, 1], [1, 2]],
        pole_order="lexicographic 0..11 triples, last varies fastest",
        columns="xyw xyw xyw",
        words=words,
    )


if __name__ == "__main__":
    data = run(sys.argv[1])
    output = ROOT / (data["arm"] + ".json")
    if "--save" in sys.argv:
        with output.open("x") as f:
            f.write(json.dumps(data, separators=(",", ":")) + "\n")
    else:
        assert json.loads(output.read_text()) == data
    print(data["arm"], len(data["words"]), len(set(data["words"])))
