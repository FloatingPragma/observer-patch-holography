"""Use two recorded temporal gaps to predict a held current on one historical guide."""
from hashlib import sha256
import json
import math
from pathlib import Path
import sys

from ..collider_dispersion import study

HERE = Path(__file__).resolve().parent


def reading():
    records = {x.mode: x for x in study.load() if x.board == "l202" and x.n == 18
               and x.fixture == 4293383343 and x.panel == "exchange"}
    a,b,h = [records[j] for j in (3,5,6)]
    diff = [b.energy[0]-a.energy[1], b.energy[1]-a.energy[0]]
    # For every R >= 0, dK/dp = c^2 p/sqrt(R^2+c^2 p^2) is nondecreasing on p>0.
    secant_low = diff[0] / (b.p-a.p)
    assert secant_low > h.speed[1]
    # Estimate one amplitude in K(k)=offset+A(1-cos k); the offset cancels.
    calibration = [v/(math.cos(a.p)-math.cos(b.p)) for v in diff]
    inertia = [1/calibration[1],1/calibration[0]]
    predicted = [w * math.sin(h.p) for w in calibration]
    assert h.speed[0] <= predicted[0] <= predicted[1] <= h.speed[1]
    # A shell-compatible current forbids hidden 8-pi clock windings on all three modes.
    assert all(x.p * x.speed[1] < 4*math.pi for x in (a,b,h))
    return {"scope":"commissioned 18-port exchange guide in historical archive; simulated detector counts",
            "fixture":a.fixture, "pointer_sha256":study.COUNTER_DIGEST,
            "clock_modes":[a.mode,b.mode],"kinetic_frequency_intervals":[a.energy,b.energy],
            "translation_radians_per_port":[a.p,b.p,h.p],
            "held_mode":h.mode,"mode_6_clock_used_in_prediction":False,
            "lower_bound_on_held_speed_for_all_positive_energy_mass_shells":secant_low,
            "observed_held_current_interval":h.speed,
            "cosine_amplitude_interval_from_two_clocks":calibration,
            "guide_inverse_curvature_interval":inertia, "cosine_held_current_interval":predicted,
            "counts_already_examined_in_prior_experiments":True}


if __name__ == "__main__":
    result = json.dumps(reading(),indent=2)+"\n"
    if "--check" in sys.argv:
        if result != (HERE/"guide.json").read_text():
            raise ValueError("Guide receipt changed")
    else:
        (HERE/"guide.json").write_text(result)
