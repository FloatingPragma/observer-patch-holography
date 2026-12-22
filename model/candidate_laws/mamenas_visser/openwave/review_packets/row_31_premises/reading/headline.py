"""Offline signed-record inference for the central probe; Python standard library."""
import argparse
import cmath
import json
import math
from pathlib import Path

HERE=Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE/name).read_text())


def observed(positive_negative, shots):
    return (positive_negative[0]-positive_negative[1])/shots


def check(raw=False):
    contact=read("results.json")
    field=read("field_records.json")
    for i,lab in contact["labs"].items():
        n=contact["shots_per_bank"]
        calibration=lab["spin_return"]
        delta=complex(*(observed(calibration[k],n) for k in ("X","Y")))
        g=delta/abs(delta)
        if raw:
            g=(1+g)/2
        r=1/(2*g-1)
        surface=g*g/(2*g-1)
        if abs(r)>=.66:
            raise ValueError("the native booking alternative has no resolved localized radial pole")
        bank=lab["boards"]["320"]["records"]["calibrated_envelope"]["1"]
        counts=bank["path_counts_plus_minus_other_first_refusal"]
        assert all(sum(v)==n for v in counts.values())
        measured=complex(*(observed(counts[k],n) for k in ("X","Y")))
        phi=cmath.phase(measured)
        if not -.39<phi<-.34 or abs(phi-cmath.phase(surface))>.02:
            raise ValueError("the measured mode did not return its independently predicted clock phase")
        print(i,"tail",round(abs(r),6),"surface phase",round(cmath.phase(surface),6),"read",round(phi,6))
    cell=field["1"]["distributed_field"]
    for d,expected in enumerate((1/90,-7/180,-1/18)):
        for obs in cell["lab"].values():
            y=obs["inferred_voltages"][d]
            assert abs(y-expected)<obs["simultaneous_99pct_halfwidths"][d]
    data=field["320"]["distributed_field"]
    for name,a in data["lab"].items():
        n=a["mobile_shots_per_bank"]
        cx=a["mobile_impulse"]
        def y(key):
            return observed(cx[key]["1"]["XY_plus_minus_wrong_address_refusal"]["Y"],n)
        diff=y("source")-y("uniform")
        error=2*math.sqrt(2*math.log(2*2048/.01)/n)
        if diff+error>=0:
            raise ValueError("the moving polarization did not detect the distributed source")
        print(name,"Green material minus uniform Y",round(diff,9),"+/-",round(error,9))
    assert all(not board["distributed_field"]["source_poles_whose_attractive_offset_exceeds_own_half_power_width"]
               for board in field.values())
    print("Native contact pole and operational Green coupling pass. Hydrogen-like energy series unestablished.")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mutate",action="store_true",help="replace the fixed bank by one unconditioned live source sign")
    flags=parser.parse_args()
    try:
        check(flags.mutate)
    except ValueError as failure:
        raise SystemExit(str(failure)) from failure

