"""Two ordinary colour steps calibrate complementary longitudinal contractions."""

from hashlib import sha256
import json
from math import log
from pathlib import Path
import numpy as np

from . import contact_tensor as t
from . import stationary_pair as st

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
FIELDS = ("energy", "pressure", "flux")


def mono(word):
    trial = np.zeros((243, 243), complex)
    j = int(word, 3)
    trial[j, j] = 1
    return trial


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def read():
    ref, _, layers, _ = t.j.prepare()
    psi, _ = st.launch()
    a, _ = layers
    mirror = t.sb.MIRROR
    ops = t.c.effects(), t.pulses(), t.survey.meter()
    weights = np.array([t.sb.tickets(v) for v in t.sb.SPEED])
    blank, received = t.reports(ref, layers, ops)
    # Zero-based colours. Prepare the B contrast at release by
    # pulling the reflected word back through A.
    sources = dict(
        reference=ref,
        psi=psi,
        uniform_word=mono("00000"),
        left=mono("00111"),
        right=a.conj().T @ mono("11100") @ a,
        outer=mono("01111"),
    )
    rows = {}
    for name, trial in sources.items():
        record = t.sb.run(trial, layers)[0]
        measures = []
        for origin in range(2):
            sample = (
                trial
                if origin == 0
                else (a @ trial @ a.conj().T)[np.ix_(mirror, mirror)]
            )
            local, remote = t.reports(sample, layers, ops)
            up = t.combine(local, blank)
            down = t.combine(remote, received)
            assert abs(up + down).max() < 1e-12
            # 2400 times radius divided by ln 2 after 1/600 ticket pooling.
            moments = 4 / log(2) * (weights @ up) * np.arange(1, 4)
            pressure = 16 / 9 * (moments[1:].mean(axis=0) - moments[0]) - moments[0]
            # Common physical direction. Only B's slot order is mirrored.
            speeds = np.array([0, -3 / 5, 3 / 5, 15 / 17]) * (-1) ** origin
            survey = np.array([t.sb.tickets(v) for v in speeds])
            assert survey.min() >= 0 and survey.sum(axis=2).max() <= 1200
            directional = 4 / log(2) * (survey @ (-down)) * np.arange(1, 4)
            measures.append(
                dict(
                    local=pack(up),
                    remote=pack(down),
                    rest=pack(moments[0]),
                    directional=pack(directional),
                    pressure=pack(pressure),
                )
            )
        rows[name] = {key: record[key] for key in (*FIELDS, "first", "repeat")}
        rows[name]["moments"] = measures
    return dict(
        chart=json.loads(t.j.OUT.read_bytes())["chart"],
        reference_sha256=sha256(t.j.WITNESS.read_bytes()).hexdigest(),
        unit=UNIT,
        origins=["A", "B"],
        velocities=["0", "-3/5", "3/5", "15/17"],
        slots="mirrored on B, holder vectors in original order",
        moments="unit admixture from the correlated reference",
        trials=rows,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
