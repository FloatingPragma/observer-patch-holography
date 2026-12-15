"""An exchange with the donor and a weak-centre turn confined to the receiving arm."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm, schur

from ....dynamics import Sector
from . import displacement as meter

guide = meter.guide
ARM = guide.PATH[2:]
DONOR = guide.PATH[1]


def booking(fields):
    """Number D and the receiving arm 0 to 8. Keep the two parked links common."""
    labels = dict(enumerate([5]+[4, 0]*4))
    return Sector([(j, j+1) for j in range(8)], labels, fields[1:9])


def source(s, preparation):
    """A transfer to arm site zero. Compare a product with the two paired launches."""
    v = s.launch()
    if preparation != "product":
        for j in (1, 3, 5, 7):
            v = (v-v[s.swaps[j]])/np.sqrt(2)
        if preparation == "across":
            for j in (2, 4, 3, 6, 5, 4):
                v = v[s.swaps[j]]
    return v[s.swaps[0]]


def routes(s, active=True):
    """Interfere eight whole transpositions. The flag retains only donor changes."""
    words = np.array(s.words)
    loc = np.arange(len(words))
    live = words[:, 0] != 5
    rows = loc[live]
    order = np.zeros((len(words), len(words)), dtype=int)
    for k in range(8):
        targets = loc
        for j in (*range(k+1), *range(k-1, -1, -1)):
            move = s.swaps[j]
            if not active:
                # The control parks only neutral-neutral moves of this instrument.
                move = np.where((words[:, j] == 5) | (words[:, j+1] == 5), move, loc)
            targets = move[targets]
        order[targets, loc] += 1
    raw = order[np.ix_(rows, rows)]
    donor = words[rows, 0]
    flag = raw*(donor[:, None] != donor)
    z = (-1)**np.count_nonzero(words[rows, 1:], axis=1)
    return rows, raw, flag, z


def mobile(s, layers, rows, inputs):
    """Include the donor in the priority order. Compare all fixed-inventory lines."""
    sweep = np.eye(len(s.words))
    for group in layers:
        sweep = expm(-1j*s._generator(group)) @ sweep
    tri, basis = schur(sweep, output="complex")
    values = tri.diagonal()/abs(tri.diagonal())
    eye = np.eye(len(values))
    assert np.linalg.norm(sweep@basis-basis*values) < 1e-10
    assert np.linalg.norm(basis.conj().T@basis-eye) < 1e-10
    gap = (abs(values[:, None]-values)+eye).min()
    assert gap > 8e-7
    trial = np.zeros((len(values), inputs.shape[1]), complex)
    trial[rows] = inputs
    returned = np.array(s.words)[:, 0] == 5
    stops = []
    for _ in range(3):
        trial = sweep@trial
        stops.append((abs(trial[returned])**2).sum(axis=0))
    return dict(minimum_chord=round(float(gap), 10), lower_at_donor=np.round(stops, 11).tolist())


def trial(s, layers, joined):
    rows, raw, flag, z = routes(s)
    _, rival, marked, _ = routes(s, False)
    position = np.argmax(np.array(s.words)[rows, 1:] == 5, axis=1)
    turns = []
    for group in layers:
        active = [j-1 for j in group]
        h = s._generator(active)[np.ix_(rows, rows)]
        turns.append(expm(-1j*h))
    step = turns[1] @ turns[0]
    preparations = ["adjacent", "across", "product"]
    v = np.column_stack([source(s, name)[rows] for name in preparations])
    for _ in range(5):
        v = step@v
    v = np.exp(.1j*(position//2))[:, None]*v
    for _ in range(3):
        v = step@v

    def detect(a):
        return np.array([(abs(a[position == j])**2).sum(axis=0) for j in range(8)]).T

    def ports(swaps):
        first = swaps@(z[:, None]*v)
        last = z[:, None]*(swaps@v)
        bright, dark = [detect((first+sign*last)/16) for sign in (1, -1)]
        missed = 1-(bright+dark).sum(axis=1)
        return dict(bright=bright.round(11).tolist(), dark=dark.round(11).tolist(),
                    missed=missed.round(11).tolist())

    return dict(preparations=preparations, charge=detect(v).round(11).tolist(),
                released=mobile(s, joined, rows, v),
                all_returns=ports(raw), changed_donor=ports(flag),
                parked=ports(rival), parked_change=ports(marked))


def read(mounted=False):
    chart, _ = guide.wiring(mounted)
    data = Path(guide.__file__).with_suffix(".json").read_bytes().replace(b"\r\n", b"\n")
    receipt = json.loads(data)
    assert all(receipt[key] == value for key, value in chart.items())
    order = sorted(range(8), key=lambda j: chart["priorities"][j+1])
    groups = guide._layers([(j, j+1) for j in order])
    joined = [[order[j] for j in group] for group in groups]
    panels = [dict(field=row["field"], **trial(booking(row["fields"]), chart["layers"], joined))
              for row in receipt["panels"] if not row["flat"]]
    return dict(manifest_sha256=chart["manifest_sha256"], setup_sha256=sha256(data).hexdigest(),
                donor=DONOR, arm=list(ARM), joined=joined, panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    guide.push.m.cli(read, __file__)
