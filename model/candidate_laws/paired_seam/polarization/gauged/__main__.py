"""Report finite bounds and exact small-system probabilities separately."""

from dataclasses import asdict
import json

from ....reciprocal_seam_v5.spheres import PINS
from ....reciprocal_seam_v6.geometry import load_sphere
from ..law import Law, hopping
from .balanced import release as balanced
from .contact import panel, physical
from .echo import clock, decode, elapsed, forecast, guaranteed_error, instrument, signed, tilt_band
from .law import Gauge, certificate, charges
from .mobile import forecast as flight
from .neutral import line


TWIST = .00015
TILT = .0001
ERROR = 1e-10
BRANCHES = ("global", "centre", "electric")


def exact(g, homes, spins, p, mass, gauge):
    t = panel(hopping(g), homes, spins)
    system = physical(t, len(homes), p, mass, gauge)
    fresh = system.launch()
    counts = system.ports(fresh, TWIST)
    row = {
        "homes": homes, "spins": spins, "charge": p, "mixing": mass,
        "basis_size": len(fresh), "minus_y": system.tilt(fresh, TILT),
        "twist_counts": counts, "compatible": decode(counts, ERROR),
        "transfer": system.transfer_echo(fresh, .001),
    }
    if len(homes) == 2:
        reference = system.levels(len(t))[0]
        row["anchored_gaps"] = [float(system.levels(len(t)+s)[0]-reference) for s in (-1, 1)]
    return row


def calculate(level, *, with_flight=False):
    g = load_sphere(level)
    t = hopping(g)
    cert = certificate(g)
    receiver = int(g["nb"][0, 0])
    meter = instrument(t, 1, 18, 0, receiver)
    baseline = instrument(t, 1, 0, 0, receiver)
    duration = elapsed(clock(TILT), 2*ERROR)
    masses = {k: v[0]*cert.magnitude for k, v in Law().blocks().items()}
    wc, ww = masses["colour"], masses["weak"]
    electric = charges("electric")
    v = meter.kinetic_square
    lines = {
        "colour_pair_all_branches": line([wc]*2, electric[:2], [1, -1], v),
        "weak_pair_centre_or_global": line([ww]*2, charges("centre")[3:], [1, -1], v),
        "four_electric_or_global": line([wc]*3+[ww], electric[:4], [1]*4, v),
    }
    result = {
        "level": level, "sha256": PINS["levels"][str(level)]["archive"],
        "selection": cert, "observer": meter, "neutral_pulses": lines,
        "twist_radius_below": guaranteed_error(meter, TWIST),
        "tilt_recovered_envelope": {
            k: [signed(c, 2*ERROR, duration, meter) for c in tilt_band(m, meter, TILT)]
            for k, m in masses.items()},
        "transfer_recovered_envelope": {
            k: forecast(meter, baseline, m, .001, ERROR) for k, m in masses.items()},
    }
    if with_flight:
        result["mobile"] = flight(g)
        result["neutral_release"] = balanced(g)
    return result


def main():
    g = load_sphere(1)
    corner = list(map(int, g["corner_loops"][0]))
    gauge = Gauge(branch="electric")
    report = {
        "source": "Paired Seam with cyclic links. Finite inequalities and reduced calculations.",
        "wiring_release": PINS["release"], "seed": PINS["seed"],
        "profiles": Law(), "link_charges": {b: charges(b) for b in BRANCHES},
        "kappa_and_beta_for_readings": [gauge.kappa, gauge.beta],
        "twist_gate": TWIST, "tilt_gate": TILT, "transfer_gate": .001, "radius": ERROR,
        "spheres": [calculate(level, with_flight=True) for level in range(1, 5)],
        "one_component": [exact(g, corner[:2], 2, p, 12, gauge) for p in (0, 2, -3, -1, 3)]
                         + [exact(g, corner, 1, 3, 12, gauge)],
    }
    print(json.dumps(report, indent=2, allow_nan=False, default=asdict))


if __name__ == "__main__":
    main()
