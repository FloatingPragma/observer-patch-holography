"""Two-sided harmonic continuation on registered owner centers, using an external radial bulk."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from model.executable_model import federation
from ..ranged_field.metrology import angle_chart, triangles, unit

HERE = Path(__file__).resolve().parent
DESIGN_SHA = "c0de80b2924b7171e177d0e5ad2b4f80ae008695985d2e041c8960f13e7b5c65"
ARCHIVE = HERE.parent/"ranged_field/records.json.gz"
ORDER = 1024


def harmonics(x, rho, exterior=False):
    # Unit normal-flux source Y_l has jump (2l+1)/R. The addition
    # theorem contributes 2l+1, leaving 1 per Legendre polynomial.
    old, new = np.ones_like(x), x.copy()
    weight = rho
    value = old + weight*new
    for ell in range(1,ORDER):
        nxt = ((2*ell+1)*x*new-ell*old)/(ell+1)
        old, new = new,nxt
        weight *= rho
        value += weight*new
    return rho*value if exterior else value


def evaluate(cells, level, archive):
    centers = unit(triangles(level).sum(axis=1))
    angles = angle_chart(federation(level),level)
    if not np.allclose(angles,archive["angular_centres"],rtol=0,atol=5e-13):
        raise ArithmeticError("changed independently enrolled receiver positions")
    dot = np.clip(centers@centers.T,-1,1)
    np.fill_diagonal(dot,1)
    # Spherical symmetry repeats pair angles. Save the certified maximum
    # displacement from rounding only for the independent multipole computation.
    distinct, inverse = np.unique(np.round(dot,14),return_inverse=True)
    inverse = inverse.reshape(dot.shape)
    coord_error = float(abs(dot-distinct[inverse]).max())
    def differential(g):
        return g[:,0]-g.mean(axis=1)
    radial = {}
    for rho in (7/8,31/32):
        cases = {}
        for side in ("interior","exterior"):
            outside = side=="exterior"
            ratio = 1/rho if outside else rho
            direct = 1/np.sqrt(1+ratio**2-2*ratio*dot)
            series = harmonics(distinct,rho,outside)[inverse]
            actual = differential(series)
            direct_contrast = differential(direct)
            delta = float(np.max(np.abs(actual-direct_contrast)))
            # |P_l(t)| <= 1. The gradient of the closed Green denominator
            # in its directional cosine is bounded by rho/(1-rho)^3.
            tail = 2*rho**(ORDER+1)/(1-rho)
            coordinate_bound = 2*rho*coord_error/(1-rho)**3
            if delta>tail+coordinate_bound+2e-10:
                raise ArithmeticError("harmonic jump and spatial Green evaluation disagree")
            cases[side] = {"radius_in_units_of_R":ratio,
                           "max_discrepancy_all_source_reference_receivers":delta,
                           "neutral_source_truncation_bound":tail,
                           "neutral_source_angular_roundoff_bound":coordinate_bound}
        radial[str(rho)] = cases
    # Off the source, the reference has the same divergent self field at
    # every owner. Take potential differences before the radial limit.
    boundary = np.zeros_like(dot)
    off = ~np.eye(len(dot),dtype=bool)
    boundary[off] = 1/np.sqrt(2*(1-dot[off]))
    field = differential(boundary)
    bins = np.clip(np.ceil(6*angles/np.pi).astype(int),0,6)
    means = {b:float(field[bins==b].mean()) for b in range(1,7) if (bins==b).any()}
    tests = []
    for lab in archive["labs"]:
        obs=lab["angular_field"]["bins"]
        if 2 not in means or 4 not in means:
            tests.append({"status":"inconclusive; missing calibration band"})
            continue
        a,b=np.array(obs["2"]["clock_99"]),np.array(obs["4"]["clock_99"])
        if min(a)-max(b)<=0 or means[2]<=means[4]:
            tests.append({"status":"inconclusive; unresolved calibration drop"})
            continue
        held = {}
        for h in (3,5,6):
            if h not in means:
                continue
            w = (means[h]-means[4])/(means[2]-means[4])
            forecast = [w*x+(1-w)*y for x in a for y in b]
            read = obs[str(h)]["clock_99"]
            residual = [read[0]-max(forecast),read[1]-min(forecast)]
            held[str(h)] = {"forecast_99":[min(forecast),max(forecast)],
                            "archived_clock_99":read,"held_minus_forecast_99":residual,
                            "compatible":bool(residual[0]<=0<=residual[1])}
        tests.append({"held":held})
    return {"cells":cells,"owner_count":len(centers),"calibration_bins":[2,4],
            "deposited_radius_units":1, "max_input_angular_cosine_roundoff":coord_error,
            "same_site_reference_magnitude_at_interior_rho":"1 / [owner_count * (1-rho)]",
            "nonhome_common_finite_gauge_by_bin":means, "two_sided_radial_checks":radial,
            "archived_observer_tests":tests}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args=parser.parse_args()
    if hashlib.sha256((HERE/"SPHERICAL_DESIGN.md").read_bytes()).hexdigest()!=DESIGN_SHA:
        raise ValueError("changed spherical diagnostic design")
    archive=json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    paths = [HERE/"SPHERICAL_DESIGN.md",Path(__file__),ARCHIVE,HERE.parent/"ranged_field/metrology.py"]
    result={"source_sha256":{str(p.relative_to(HERE.parent)):hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
            "multipole_order":ORDER, "boards":{str(n):evaluate(n,l,archive["boards"][str(n)])
                                                for l,n in enumerate((20,80,320))}}
    target=HERE/"spherical.json"
    text=json.dumps(result,allow_nan=False,indent=2)+"\n"
    if args.write:
        target.write_text(text)
    elif text!=target.read_text():
        raise ValueError("spherical diagnostic differs from receipt")
    else:
        print("reproduced spherical.json")


if __name__=="__main__":
    main()
