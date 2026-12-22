"""An opening-voltage prediction from the stopped clock at one home."""

import json
from pathlib import Path
import sys
from collections import Counter
import numpy as np
from ..unison_tally.meters import require, OPEN, OTHER
from ..unison_aperture.watch import law as watch
from ..unison_aperture.stop.read import angle, agree
from ..unison_aperture.inverse import Band, obs
from ..unison_return_field.replay import delivered
from .law import LAW, WIDTH, PANELS, settings
from .read import launch

U = 1_000_000


def infer(brake, hold):
    # No controller tag, fine timer, fringe, second clock or analyzer.
    # Use one resolved earlier current to determine polarity.
    if min(brake[8], U - brake[8]) < 10 or brake[8] != hold[8]:
        return
    if brake[10] != U or hold[10] != U or hold[0] != U or hold[2] != 0:
        return
    if hold[14] != hold[15] or min(brake[11], hold[11]) <= 0:
        return
    # A resolved drive rules out an unresolved ordinary kick.
    if abs(hold[14]) <= (brake[11] + hold[11] + 2) * 0.5001e-6 + 1:
        return
    if abs(brake[2]) < 100 or abs(abs(brake[14] - brake[15]) - abs(brake[2])) > 1:
        return
    sign = int(np.sign(int(brake[2]) * int(brake[14] - brake[15])))
    rate = angle(brake / U, hold / U)
    if rate.l > 0:
        return sign, 2 * rate


def speed(mass, drive):
    # Invert |drive| = v/2 + 2 M v/(1-v^2) on [0,1).
    def root(lower):
        a, b = 0.0, 1.0
        for _ in range(44):
            v = Band((a + b) * 0.5)
            f = (v / 2 - drive) * (1 - v * v) + 2 * mass * v
            below = f.h < 0 if lower else f.l <= 0
            if below:
                a = v.l
            else:
                b = v.l
        return a if lower else b

    return Band(root(True), root(False))


def predict(mass, polarity, share, opening):
    if abs(opening) < 1e-4:
        return
    sign = 1 if opening > 0 else -1
    distance = 1 - obs(share) if sign * polarity > 0 else obs(share)
    v = speed(mass, obs(abs(opening)))
    if v.h >= distance.l or v.width() > 0.01:
        return
    return obs(opening) - sign * v


def single(lab, higher):
    # This home alone supplies every input and the check.
    unit = int(lab[:, OTHER].max() - lab[:, OPEN].max())
    bank = lab[:, -WIDTH:].astype(np.int64)
    bank = bank[bank[:, 0] > 0]
    bank = bank[np.argsort(bank[:, 0])]
    if len(bank) < 3:
        return {}
    require(unit > 0 and (np.diff(bank[:, 0]) == unit).all(), "home marks")
    r = bank[:, 6:-18].reshape(len(bank), 3, 26)
    local = {}
    for s, k in np.argwhere((r[:, :, 10] == U) & (r[:, :, 2] == 0)):
        if s == 0 or s + 1 >= len(r):
            continue
        outcome = infer(r[s - 1, k], r[s, k])
        if outcome is None:
            continue
        q, mass = outcome
        share = r[s, k, 8] / U
        opening = r[s + 1, k, 14] / U
        g = 1 if higher[k] else -1
        future = predict(mass, q, share, g * opening)
        free = r[s, :, 10].sum() == U
        # Reveal the next close only here. Score every issued prediction.
        actual = g * r[s + 1, k, 15] / U
        match = future is not None and agree(future, obs(actual))
        volts = g * opening, actual
        weighed = None
        y = r[s + 1, k]
        if (
            y[0] == U
            and y[10] == U
            and y[9] == 0
            and 10 <= y[8] <= U - 10
            and abs(y[2]) >= 100
        ):
            weighed = launch(volts)
        local[int((bank[s, 0] - bank[0, 0]) // unit), int(k)] = dict(
            mark=int(bank[s, 0]),
            q=q,
            rate=mass.values(),
            opening=float(volts[0]),
            predicted=future.values() if future is not None else None,
            actual=float(actual),
            match=bool(match),
            free=bool(free),
            pieces=int(y[0] // U),
            weighed=weighed.values() if weighed else None,
            agrees=bool(weighed and agree(weighed, mass)),
        )
    return local


def read(info, tape, name, arm):
    if arm != "axial":
        return {}, {}
    near = info["neighbors"]
    # Associate only the contact and the local echo count. Look at the
    # other endpoint after forming all predictions independently.
    all_homes = [
        single(tape["lab"][:, i], np.array(row) > i) for i, row in enumerate(near)
    ]
    c = Counter()
    example = miss = None
    for i, home in enumerate(all_homes):
        for (s, k), a in home.items():
            j = near[i][k]
            b = all_homes[j][s, near[j].index(i)]
            require(
                all(
                    a[field] == b[field] for field in a if field not in ("free", "mark")
                ),
                "matched report",
            )
            if i >= j:
                continue
            c["seen"] += 1
            if a["weighed"]:
                c["read"] += 1
                c["agrees"] += int(a["agrees"])
            if not a["predicted"]:
                continue
            c["issued"] += 1
            c["correct"] += int(a["match"])
            c["miss_multiple"] += int(not a["match"] and a["pieces"] > 1)
            pair = a["free"] and b["free"]
            c["clear"] += int(pair)
            c["clear_correct"] += int(pair and a["match"])
            item = dict(a, i=i, j=j, other=b["mark"], clear=pair)
            if a["q"] < 0 and pair and example is None:
                example = item
            if not a["match"] and miss is None:
                miss = item
    return dict(counts=dict(c), example=example, miss=miss), {}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    require(sys.argv[2] in ("rail", "aperture"), "arm")
    bench = sys.argv[2] == "aperture"
    for panel in sys.argv[3:] or PANELS:
        selected = {}
        for name, key, spec, a, b in delivered(
            root / panel,
            watch.LAW if bench else LAW,
            watch.settings(panel) if bench else settings(panel),
            read,
        ):
            if a:
                selected[name + key] = a
                print(panel, name, key, a["counts"], flush=True)
        (root / panel / "single.json").write_text(
            json.dumps(selected, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
