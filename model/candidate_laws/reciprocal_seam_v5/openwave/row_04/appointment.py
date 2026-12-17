"""Public refusal codes and the incoming electric booking slot near B."""

import json
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path

import numpy as np

from ... import marginals as m
from ... import spheres
from . import strict_component as c

BASE = 1565594280
DATA = Path(__file__).with_suffix(".json")


def extract(folder=c.stream.DEFAULT.parent):
    """Optional four sibling reads. Material indices need not be address-aligned."""
    assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == c.stream.PIN

    def table(name, dtype, width):
        return np.memmap(folder / "material" / name, dtype, "r").reshape(-1, width)

    keys = table("keys.u64", "<u8", 1)[:, 0]
    rows = table("rows.u8", "u1", 48)
    ports = table("ports.u8", "u1", 3)
    back = table("reverse.u8", "u1", 3)
    adj = table("neighbors.u32", "<u4", 3)
    sample = {}
    for h in range(BASE, BASE + 4):
        i = bisect_left(keys, h)
        assert keys[i] == h
        sample[str(h)] = {
            "index": i,
            "neighbours": keys[adj[i]].tolist(),
            "back": back[i].tolist(),
            "ports": ports[i].tolist(),
            "row": rows[i, :24].tobytes().hex(),
            "inbox": rows[i, 37:40].tolist(),
        }
    return {"manifest": c.stream.PIN, "family": sample}


def panel():
    homes, route, edges = c.read()
    assert route[1:] == tuple(BASE + i for i in (6, 1, 3, 2))
    data = json.loads(DATA.read_bytes())
    assert data["manifest"] == c.stream.PIN
    family = [data["family"][str(BASE + i)] for i in range(4)]
    for i in (1, 2, 3):
        for k in ("index", "neighbours", "row"):
            assert family[i][k] == homes[BASE + i][k]
    board = {
        "neighbors": np.array([r["neighbours"] for r in family]) - BASE,
        "reverse": np.array([r["back"] for r in family]),
        "mouths": np.array([r["ports"] for r in family]),
        "primary_rows": np.array([list(bytes.fromhex(r["row"])) for r in family], "u1"),
    }
    # The later public check at 287 is no longer needed.
    order = [(i, j) for t, i, j in edges if t != 12]
    assert order[0] == (BASE + 1, BASE + 6)
    loads = {k: bytes.fromhex(r["row"])[0] for k, r in homes.items()}
    weights = m.distribution(loads, order, set(range(len(order))), route[1:])
    return board, weights, family[3]["inbox"]


def readings(board, word, strict=5, original=2):
    """Only booking inputs on the four siblings. Other links never enter a ballot."""
    wall, x, y, end = word
    rows = board["primary_rows"].copy()
    # Strip every archived result. Ballots and enrollment alone enter selection.
    rows[:, 1:4] = rows[:, 22:] = 255
    rows[:, 4:7] = np.where(rows[:, 4:7] >> 4 == 3, 48, 0)
    rows[1, 3] = board["neighbors"][1].tolist().index(6)
    visits = np.zeros((4, 12), "u1")
    # The first birth has tag BIRTH. Preserve custody only if its mate stayed.
    held = x == m.BIRTH
    assert x in (m.BIRTH, 2) and y in (2, m.MOVED_HOME, m.MOVED_FORMED)
    assert end in (m.HOME, 2)
    rows[1:4, 2] = [2 if held else 0, int(end == m.HOME), {2: 0, 3: 1, 4: 2}[y]]
    visits[:, 11] = [
        1,  # 280 abstains regardless of custody. Keep its archived reference.
        (2 if wall == x else 5) if held else 0,
        int(end == m.HOME),
        0 if y == 2 else y,
    ]
    # Only the stationary strict source can book. Its internal link is then zero.
    electric = np.full((4, 8), spheres.ABSENT, "i1")
    electric[1, 1] = electric[3, 0] = 0
    electric[1, 6] = c.law.Q[strict]
    electric[3, 6] = c.law.Q[original if y == m.MOVED_HOME else 6]
    spheres.bookings(
        board["neighbors"], board["reverse"], board["mouths"], rows, visits, electric
    )
    return int(rows[1, 22]), int(rows[3, 22]), electric[3, [7, 3, 4]].tolist()


if __name__ == "__main__":
    board, weights, inbox = panel()
    for word, probability in weights.items():
        print(word, probability, readings(board, word))
