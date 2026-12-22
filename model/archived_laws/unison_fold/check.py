"""Did the electrical response beat the fastest instrument message?"""

from hashlib import sha256
import json
from pathlib import Path
import sys
import numpy as np
from ..chime.memory import chart
from ..unison import observer
from ..unison_loom.circuit_work.release import load, PIN
from ..unison_strip_relay.machine import longest, SOURCE, need, SETTINGS
from ..unison_strip_relay.release import run


def distances(info):
    route = longest(info["neighbors"])
    todo = [route[SOURCE]]
    d = {todo[0]: 0}
    for i in todo:
        for j in info["neighbors"][i]:
            if j not in d:
                d[j] = d[i] + 1
                todo.append(j)
    return np.array([d[i] for i in range(len(todo))])


def first(info, active, quiet):
    d = distances(info)
    found = {}
    for key, idx in [("rate", info["faces"]), ("close", chart(info)[2])]:
        v = np.abs(active[key] - quiet[key])[:, idx]
        v = v.reshape(len(v), len(d), -1).max(axis=-1)
        for t, x in enumerate(v):
            early = x * (d > t)
            if np.max(early) > 1e-10:
                h = int(np.argmax(early))
                found[key] = (t, h, int(d[h]), float(early[h]))
                break
    return found


def check(path):
    raw = (path / "manifest.json").read_bytes()
    meta = json.loads(raw)
    need(meta["law"] == "Unison Fold" and meta["kernel"] == PIN, "law")
    expected = [f"6093_{i}_{s}" for i in range(len(SETTINGS)) for s in (1, 0)]
    need([r["name"] for r in meta["releases"]] == expected, "panel")
    pair = []
    for row in meta["releases"]:
        p = path / row["name"]
        need(
            row["files"]
            == {f.name: sha256(f.read_bytes()).hexdigest() for f in p.iterdir()},
            "seal",
        )
        sample = load(p)
        records, table, _, last = observer.delivered(
            *sample, who=319, corner_bundle=True
        )
        other = observer.delivered(*sample, who=0, corner_bundle=True)[-1]
        need(
            [other, last] == row["receipts"]
            and other["active_sha256"] == last["active_sha256"],
            "receiver",
        )
        if len(pair) < 2:
            pair.append((records, table))
    (rec, a), (base, b) = pair
    need(rec == base and np.array_equal(a["lab"], b["lab"]), "preparation")
    print(path.name, sha256(raw).hexdigest(), first(rec, a, b))


if __name__ == "__main__":
    print("Unison Fold. The final law remains open.")
    root = Path(sys.argv[1])
    if len(sys.argv) == 3:
        run(root, Path(sys.argv[2]), [6093], staged=False)
    for name in ("spindle", "loom"):
        check(root / name)
