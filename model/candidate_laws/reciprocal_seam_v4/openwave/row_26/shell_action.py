"""The shell difference predicted by three independent release instruments."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path
import numpy as np
from . import regional as r
from . import mechanical as m

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def pack(x):
    return np.rint(np.asarray(x) * UNIT).astype(np.int64).tolist()


def read():
    states, layers = r.f.st.src.inputs()
    ref = states["reference"]
    sweep = layers[1] @ layers[0]
    hrs = r.channels(ref)
    p = hrs[0, -3:].sum()
    s = np.log((1 - p) / (2 * p))
    impulses = json.loads(m.OUT.read_bytes())
    old = json.loads(r.OUT.read_bytes())
    base = impulses["cases"]["reference"]
    assert old["chart"] == impulses["chart"] == r.f.st.src.shared_relays.preparation(4)
    rows = {}
    for name, pulse in base["pulses"].items():
        where = old["chart"]["holders"].index(int(name))
        rho = m.kick(ref, where)
        work = pulse["work"] / impulses["unit"]
        dq = (
            np.sum(
                r.f.st.WINDOW
                * 4
                * (np.array(base["repeat"]) - np.array(pulse["repeat"]))
            )
            / impulses["unit"]
        )
        # Record slopes after several undisturbed delays. All terminal trials use fresh copies.
        slopes = []
        for _ in range(5):
            hist = r.channels(rho)
            slope = r.tickets() @ (-(hist - hrs) * np.log(hrs)).sum(axis=1) / r.BUDGET
            slopes.append(slope)
            rho = sweep @ rho @ sweep.conj().T
        ratio = 3 * slopes[0][2] - 2 * slopes[0][1]
        assert all(abs(3 * a[2] - 2 * a[1] - ratio) < 1e-11 for a in slopes)
        assert abs(ratio - 3 * s * dq / 19) < 1e-9
        # Report the product with eta L². No length or gravitational coupling supplied here.
        mass = ratio / (20 * pi)
        bend = mass * 2 * (sqrt(8 / 9) - sqrt(3 / 4))
        length = 4 * mass / work
        rows[name] = dict(
            slopes=pack(slopes),
            work=pack(work),
            score_change=pack(dq),
            shell=pack(ratio),
            eta_L2_times_mu=pack(mass),
            eta_L2_times_spacing_slope=pack(mass / 6),
            eta_L2_times_bend_slope=pack(bend),
            required_L_over_tick=pack(length),
            minimum_extra_ticks=pack(4 - 4 * length),
        )
    contrasts = {}
    for name, row in old["cases"].items():
        a, b, c = row["slope"]
        contrasts[name] = pack((3 * c - 2 * b) / old["scale"])
    # Ask whether averaging all active costs handles the stationary control.
    fraction = old["uniform_fraction"] / old["scale"]

    def repeats(key):
        return np.array(impulses["cases"][key]["repeat"]) / impulses["unit"]

    change = 4 * (
        repeats("reference")
        - fraction * repeats("uniform")
        - (1 - fraction) * repeats("second_harmonic")
    )
    assert abs(change @ [9, 4]).max() < 1e-8
    assert abs(change - change[0]).max() < 1e-8
    return dict(
        matched_odd_change=pack(change),
        matched_action_change=pack(pi / 2 * change.sum(axis=1)),
        chart=old["chart"],
        unit=UNIT,
        inputs={f.name: sha256(f.read_bytes()).hexdigest() for f in (m.OUT, r.OUT)},
        pulse=rows,
        other_shell=contrasts,
        measured_area=None,
        measured_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
