"""Read the existing two-reader clock payload on ordinary return payments."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "acquire.py"))
LAB = R["LAB"]
CALLER, TURN = 63156, 63159


def designate(a, coords):
    # The native reader fields live at compact index 0 and the chosen odd index.
    # Exchange two complete home rows. Keep each physical door and receiver
    # priority, including missing entrance slots, in its original order.
    home = a.names.index(CALLER // 2)
    order = np.arange(a.sink + 1, dtype=np.int32)
    order[:2], order[2 * home : 2 * home + 2] = (
        order[2 * home : 2 * home + 2].copy(),
        order[:2].copy(),
    )
    homes = list(a.names)
    homes[0], homes[home] = homes[home], homes[0]
    turn = int(order[2 * a.names.index(TURN // 2) + TURN % 2])
    incoming = a.priority[order]
    mounted = replace(
        a,
        names=homes,
        bea=turn,
        near=order[a.near[order]],
        priority=np.where(incoming < 0, -1, order[incoming]).astype(np.int32),
        stock=a.stock[order],
        hand=a.hand[order],
        active=a.active[order],
        mask=a.mask[order],
    )
    assert R["name"](mounted, 0) == CALLER and R["name"](mounted, turn) == TURN
    return mounted, {p: int(order[i]) for p, i in coords.items()}


def exposure(a, coords, arm, delay, readers):
    bank = R["Settlement"](a)
    buyers, chart, watch = R["geometry"](a, coords)
    if delay:
        centre = R["RIG"]["CENTRE"]
        _, _, contacts = R["RIG"]["layout"](202)
        u = coords[centre]
        slot = 3 + list(a.priority[u]).index(coords[contacts(centre)[1]])
        while slot not in bank.words(u):
            bank.advance(limit=1)
            assert not bank.settled
    source = coords[R["RIG"]["CENTRE"]]
    before = bank.words(source).tobytes().hex()
    paid = R["arm"](bank, coords, arm)
    record = dict(paid=paid, sourcePrefix=before, books=R["words"](bank, watch))
    if readers:
        record["front"] = {
            u: bank.front[k, : bank.credit[watch[u]]].tolist()
            for k, u in enumerate((CALLER, TURN))
        }
    return buyers, chart, record


def capture():
    result = {}
    for radius, delay in ((56, 0), (60, 0), (60, 1)):
        original = LAB["WIDE"]["opening"](radius, False)
        mounted = designate(*original)
        panel = {}
        for arm in R["RIG"]["ARMS"]:
            buyers, chart, blank = exposure(*original, arm, delay, False)
            other, same, observed = exposure(*mounted, arm, delay, True)
            assert buyers == other and chart == same
            assert all(observed[key] == value for key, value in blank.items())
            panel[arm] = dict(ordinary=blank, designated=observed)
        result[f"{radius}/{delay}"] = panel
    return dict(buyers=buyers, doors=chart, trials=result)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    R["record"](HERE / "books.json.gz", capture(), bool(sys.argv[1:]))
