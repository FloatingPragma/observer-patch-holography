"""Trace the destinations of the two hands from active comparisons and reset masks."""

from itertools import combinations
from io import BytesIO
import json
from math import sqrt
from zipfile import ZipFile
import numpy as np

from . import phase_run, read, run

check = read.check
VIEW = run.HERE / "reach_view"
BOOK = {f"{10 * i + arm:03}": (arm, i) for i in range(24) for arm in range(10)}


def pin():
    return dict(**phase_run.pin(), reach=run.s.digest(run.HERE / "REACH_PLAN.md"))


def path(d, home, move=True):
    words = d["word"]
    end = words[:, :, 2] // 3 % 3
    trigger = ((words // 27 != words // 3 % 3).any(2)) & (end == 1)
    h = home
    trace = [[3, h]]
    for t in range(2, len(words)):
        slot = 3 if t == 2 else 0
        while slot < 3:
            a, b, x, _ = read.unpack(words[t, h, slot])
            if move and (a + b) % 2 and x != a:
                other = int(read.appointments(d, t, h)[slot])
                slot = read.appointments(d, t, other).tolist().index(h)
                h = other
                trace.append([t + 1, h])
            slot += 1
        if trigger[t, h]:
            return dict(trace=trace, detector=[t + 1, h])
    raise ValueError("Need the original seal labels for this path")


def routes():
    _, _, d = next(read.prior.packets(run.VIEW, run))
    return [[path(d, h, m) for h in (105, 107)] for m in (True, False)]


def report(view=VIEW):
    primary, fixed = routes()
    predicted, control = (
        {tuple(t["detector"]) for t in panel} for panel in (primary, fixed)
    )
    meta = json.loads((view / "manifest.json").read_bytes())
    for key, v in json.loads(json.dumps(pin())).items():
        if key != "numpy":
            check(meta[key] == v, "header")
    check(list(meta["cases"]) == list(BOOK), "keys")
    checked = json.loads((phase_run.VIEW / "manifest.json").read_bytes())["cases"][
        "0000"
    ]["common"]
    runs = []
    with ZipFile(view / "recordings.zip") as archive:
        check(archive.namelist() == [k + ".npz" for k in BOOK], "inventory")
        for key, (arm, j) in BOOK.items():
            raw = archive.read(key + ".npz")
            rec = meta["cases"][key]
            check(
                run.s.sha256(raw).hexdigest() == rec["file"]
                and rec["setting"] == [arm, j]
                and rec["common"] == checked,
                "recordings",
            )
            seals = rec["seals"]
            check(
                [s["receiver"] for s in seals] == phase_run.RECEIVERS + [104]
                and len({s["active_sha256"] for s in seals}) == 1,
                "delivery",
            )
            with np.load(BytesIO(raw)) as data:
                signs = data["hand"]
                lo, hi = data["offers"]
                check(
                    abs((lo - hi) / sqrt(12) - phase_run.FORECASTS[arm]["phase"])
                    < 1e-12,
                    "phase",
                )
                check(
                    signs.shape[0] > 21 and np.all((signs[21:] != 0).sum(0) == 1),
                    "seals",
                )
            if not arm:
                panel = []
            panel.append(signs)
            if arm == 9:
                group = np.stack(panel)
                seen = {
                    (int(t) + 1, int(h))
                    for t, h in np.argwhere(np.ptp(group, axis=0) > 0)
                }
                check(seen <= predicted, "out of cone")
                counts = [int((a != b).sum()) for a, b in combinations(group, 2)]
                runs.append(
                    dict(
                        stream=j,
                        changed=sorted(seen),
                        outside_control=len(seen - control),
                        counts=[counts.count(i) for i in range(3)],
                    )
                )
    return dict(
        paths=primary,
        stationary=fixed,
        n=len(BOOK),
        writes=21 * len(BOOK),
        streams_with_change=sum(bool(r["changed"]) for r in runs),
        stationary_failures=sum(bool(r["outside_control"]) for r in runs),
        counts=[sum(r["counts"][i] for r in runs) for i in range(3)],
        runs=runs,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
