"""Do consecutive station passages belong to the same recorded sign?"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from ..transit import audit_carriers, carriers, surveys
from . import fresh

HERE = fresh.HERE
STATIONS = list(audit_carriers.HOMES)


def journeys(parent, q):
    # For each station event remember the most recent cross-station leg.
    events, legs, back = {}, [], []
    for t, i in zip(*np.nonzero(q), strict=True):
        t, i = int(t), int(i)
        s, j = map(int, parent[t, i])
        if (s, j) == (-1, -1):
            events[t, i] = None
            continue
        if not (0 <= s < t and 0 <= j < len(STATIONS) and q[t, i] == q[s, j]):
            raise ValueError("invalid predecessor")
        prior = events[s, j]
        if i == j:
            events[t, i] = prior
            continue
        leg = [STATIONS[j], s + 1, STATIONS[i], t + 1, int(q[t, i])]
        events[t, i] = leg
        legs.append(leg)
        if prior is not None and prior[0] == leg[2]:
            assert prior[2] == leg[0] and prior[3] <= leg[1] and prior[4] == leg[4]
            elapsed = leg[3] - prior[1]
            stay = leg[1] - prior[3]
            back.append(
                dict(
                    origin=leg[2],
                    other=leg[0],
                    sign=leg[4],
                    local=[prior[1], leg[3]],
                    remote=[prior[3], leg[1]],
                    elapsed=elapsed,
                    intermediate=stay,
                    net=elapsed - stay,
                )
            )
    return legs, back


def one(root, receiver):
    info, tape, digest = surveys.open_survey(root, receiver)
    end = info["passes"]
    if receiver == 1279:
        q, parent, _, trips = audit_carriers.lineage(info, tape, end)
        legs, back = journeys(parent, q)
        assert legs == [
            [STATIONS[j], s, STATIONS[i], t, sign] for j, s, i, t, sign, _ in trips
        ]
    elif receiver == 0:
        tags, q = carriers.tracks(info, tape, end)[:2]
        trips, check = carriers.links(tags, q)
        parent = np.full(q.shape + (2,), -1, dtype="<i2")
        for identity in np.unique(tags[tags >= 0]):
            rows, cols = np.nonzero(tags == identity)
            assert np.all(np.diff(rows) > 0)
            parent[rows[1:], cols[1:]] = np.column_stack((rows[:-1], cols[:-1]))
        assert sha256(parent.tobytes()).hexdigest() == check
        legs, back = journeys(parent, q)
        assert legs == [
            [STATIONS[j], s, STATIONS[i], t, sign] for s, j, t, i, sign in trips
        ]
    else:
        raise ValueError("unknown receiver")
    group = {}
    for event in back:
        key = str(event["origin"]) + ">" + str(event["other"])
        group.setdefault(key, []).append(event["elapsed"])
    return dict(
        manifest=digest,
        closes=end,
        parent=sha256(parent.tobytes()).hexdigest(),
        legs=legs,
        returns=back,
        intervals=group,
    )


def run(roots, receiver):
    out = {}
    pins = (*surveys.ARCHIVES, (fresh.KEY, HERE / "fresh_l3"))
    for root, (key, pin) in zip(roots, pins, strict=True):
        seed = key.split("-")[1].split("/")[0]
        data = one(root, receiver)
        assert (
            data["manifest"] == sha256((pin / "manifest.json").read_bytes()).hexdigest()
        )
        out[seed] = data
        print(
            seed, len(data["legs"]), len(data["returns"]), file=sys.stderr, flush=True
        )
    return dict(
        plan=sha256((HERE / "RETURN_PLAN.md").read_bytes()).hexdigest(),
        stations=STATIONS,
        histories=out,
    )


if __name__ == "__main__":
    print(json.dumps(run(list(map(Path, sys.argv[2:])), int(sys.argv[1])), indent=1))
