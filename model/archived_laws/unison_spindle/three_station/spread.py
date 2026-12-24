"""How far does changing one local setting alter the delivered transactions?"""

from functools import lru_cache
from pathlib import Path
from collections import deque
import json

import numpy as np

from . import routes, settle

HERE = Path(__file__).parent
ROOTS = ("settlements", "bypass", "double")


@lru_cache(None)
def words(folder, arm):
    h = json.loads((HERE / folder / arm / "home.json").read_bytes())
    meta = json.loads((HERE / folder / "manifest.json").read_bytes())
    if meta["arms"][arm]["files"]["home.json"] != routes.rec.booking.digest(
        HERE / folder / arm / "home.json"
    ):
        raise ValueError("wrong archive")
    routes.rec.sphere.verify(h)
    return routes.rec.sphere._codes(h).reshape(1280, -1, 3), h["partners"]


def compare(left, right, knob):
    x, peers = words(*left)
    y, check = words(*right)
    assert peers == check and x.shape == y.shape
    t, e, _, _ = knob
    z = json.loads((HERE / "settlements/000/home.json").read_bytes())
    i, j = map(int, routes.rec.reader.layout(z).pair[e])
    rho = {i: 0, j: 0}
    queue = deque([i, j])
    while queue:
        h = queue.popleft()
        for a in peers[h]:
            if a not in rho:
                rho[a] = rho[h] + 1
                queue.append(a)
    different = x != y
    assert not different[:, : t - 1].any()
    changed = different[i, t - 1, peers[i].index(j)]
    # Own outgoing load only. A recorded pair word can also mention a
    # difference at the partner, one edge farther away.
    gap = (x // 3 % 3).astype(int) - y // 3 % 3
    delta = np.abs(gap[:, :, -1]).sum(0)
    assert np.all(delta <= 2) and np.all(gap[:, :, -1].sum(0) == 0)
    assert np.all(np.diff(delta[t - 1 :]) <= 0)
    launch = int(changed)
    carrier = [rho[int(a)] for a in np.flatnonzero(np.any(gap != 0, axis=(1, 2)))]
    word = [rho[int(a)] for a in np.flatnonzero(np.any(different, axis=(1, 2)))]
    assert launch == bool(carrier) == bool(word)
    return dict(
        left=left,
        right=right,
        opening=[t, e],
        different=launch,
        max_holder=max(carrier, default=None),
        max_word=max(word, default=None),
        distinct_closes=int(np.count_nonzero(delta)),
        through_stop=bool(delta[-1]),
    )


def run():
    out = []
    for f in ROOTS:
        for a in settle.ARMS:
            for i, x in enumerate(a):
                if x == "0":
                    out.append(
                        compare((f, a), (f, a[:i] + "1" + a[i + 1 :]), settle.KNOBS[i])
                    )
    for j in range(2):
        for a in settle.ARMS:
            out.append(compare((ROOTS[j], a), (ROOTS[j + 1], a), settle.BYPASS[j]))
    return out


if __name__ == "__main__":
    rows = run()
    (HERE / "spread.json").write_text(json.dumps(rows, indent=1) + "\n")
    active = [t for t in rows if t["different"]]
    print(
        len(rows),
        len(active),
        max(t["max_holder"] for t in active),
        max(t["max_word"] for t in active),
        sum(t["through_stop"] for t in active),
    )
