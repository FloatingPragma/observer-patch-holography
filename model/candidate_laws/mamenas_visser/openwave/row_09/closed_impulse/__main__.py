"""Compute two-lab complete original-start recoil and direction records."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path
import random

import numpy as np

from . import instrument as ex

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
SHOTS = 2**36
FAMILY = 4096
SEEDS = (912709, 912719)
DESIGN = "4996bdf25e255a4b8cc35b48d13f9245903ce697c617afa23ee3c008014703d1"


def draw(rng, probabilities):
    """One stdlib conditional-binomial draw, in the recorded original-launch order."""
    total = math.fsum(probabilities)
    if abs(total-1) > 2e-12 or min(probabilities) < -1e-14:
        raise ArithmeticError("incomplete original-launch disposition")
    masses = [max(0., p) for p in probabilities]
    counts = []
    left = SHOTS
    for j, p in enumerate(masses[:-1]):
        # Summing the actual remaining mass avoids loss when late cells are sparse.
        remaining = math.fsum(masses[j:])
        c = rng.binomialvariate(left, p/remaining) if left and p else 0
        counts.append(c)
        left -= c
    return counts+[left]


def crosstable(records, n, source, wire, stop):
    labels = list(records)
    names, p = [], []
    for sign, law in enumerate(source):
        released = law[1, 2]
        def add(name, weight):
            names.append(f"AB{('plus','minus')[sign]}/{name}")
            p.append(float(weight))
        add("no_release", law.sum()-released)
        mass = released/n
        add("input_sort_refused", released-mass)
        for tick in range(1, stop+1):
            add(f"tick{tick}_first_divider", .75*mass)
            add(f"tick{tick}_wire_timeout", .25*(1-wire)*mass)
            add(f"tick{tick}_second_divider", .75*.25*wire*mass)
            mass *= wire/16
        for band in labels:
            for direction, weight in zip((-1, 0, 1), records[band], strict=True):
                add(f"{band}/step{direction}", mass*weight)
    return names, p


def summarize(names, counts, band):
    by_direction = [sum(c for tag, c in zip(names, counts, strict=True)
                        if tag.endswith(f"/{band}/step{d}")) for d in (-1, 0, 1)]
    n = sum(by_direction)
    if not n:
        return {"crossings": by_direction, "speed": None, "interval": [-1., 1.]}
    v = (by_direction[2]-by_direction[0])/n
    half_width = math.sqrt(2*math.log(2*FAMILY/.01)/n)
    return {"crossings": by_direction, "speed": v,
            "interval": [max(-1., v-half_width), min(1., v+half_width)]}


def finite_mass(q, interval):
    if q < 0:
        interval = [-interval[1], -interval[0]]
    if interval[0] <= 0 or interval[1] > 1:
        return None
    def inverse(v):
        return abs(math.sin(q))*math.sqrt(max(0., 1/v**2-1))
    return [inverse(interval[1]), inverse(interval[0])]


def twist(gamma):
    curvature = 1/math.tan(gamma)
    # Smooth periodic continuation with identical values AND first derivatives at every
    # sampled cyclic character. Its local quadratic coefficient can be changed freely.
    scale = curvature/32**2
    twists = [2*math.pi*k/n for n in (8, 16, 32) for k in range(n)]
    maximum_phase = max(abs(scale*(1-math.cos(32*q))) for q in twists)
    maximum_speed = max(abs(32*scale*math.sin(32*q)) for q in twists)
    test = math.pi/32
    return {"continuation_length": 32, "fixed_coefficient": scale,
            "periodic_max_phase_difference": maximum_phase,
            "periodic_max_velocity_difference": maximum_speed,
            "original_curvature_at_zero": curvature, "second_curvature_at_zero": 2*curvature,
            "original_inverse_curvature": 1/curvature, "second_inverse_curvature": .5/curvature,
            "changed_boundary_twist": test, "changed_boundary_phase_difference": 2*scale}


def run():
    if sha256((HERE/"DESIGN.md").read_bytes()).hexdigest() != DESIGN:
        raise ValueError("changed registered study design")
    all_sources = {arm: ex.source(arm)[0] for arm in ("hot", "cold", "ordinary")}
    guide_cases = [(level, arm, kick, sorted_bands, stop)
                   for level in range(3) for arm in ("active", "idle", "disconnected")
                   for kick in (-1, 0, 1) for sorted_bands in (False, True) for stop in (1, 2, 3)]
    laws = {case: ex.last_crossings(*case) for case in guide_cases}
    receipts = []
    calibration = {}
    for level in range(3):
        guide, _, _, directions = ex.apparatus(level, "active")
        n = len(guide["cells"])
        calibration[str(n)] = {"owners": list(guide["cells"]), "primitives": guide["primitives"],
                                "pulse_destinations_from_each_site": directions,
                                "parked_destinations": ex.apparatus(level, "disconnected")[3],
                                "standing_half_trace": laws[(level,"active",0,True,1)][1]}
    gamma = math.acos(calibration["8"]["standing_half_trace"])
    prior = json.loads((HERE.parent/"positive_branch/results.json").read_bytes())
    for lab in prior["labs"]:
        for level in range(3):
            guide=ex.route(level)
            table=calibration[str(len(guide["cells"]))]
            panel=lab["panels"][f"f_over_e/{guide['board'].cells}"]["reading"]
            bounds=panel["centered_frequency_interval_99"]
            table.setdefault("independent_clock_prediction_99", {})[str(lab["seed"])]=[
                math.tan(bounds[0]), math.tan(bounds[1])]
    for seed in SEEDS:
        rng = random.Random(seed)
        src = {arm: draw(rng, t.ravel()) for arm,t in all_sources.items()}
        recoil, tests = [], []
        for level in range(3):
            n = len(ex.route(level)["cells"])
            for kick in (-1,0,1):
                for support_on in (True,False):
                    admitted, _, pair, error = ex.plate(n,kick,support_on)
                    passing = (kick % n, ((-kick if support_on else 0) % n))
                    names, probs = [], []
                    for s,t in enumerate(all_sources["hot"]):
                        released=t[1,2]; mass=admitted*released
                        names += [f"sign{s}/no_release",f"sign{s}/initial_filter_refused",
                                  f"sign{s}/joint_target",f"sign{s}/other_joint_bins"]
                        probs += [t.sum()-released,released-mass,mass*pair[passing],
                                  mass*max(0., 1-pair[passing])]
                    recoil.append({"N": n,"impulse":kick,"support_on":support_on,"target_bins":passing,
                                   "simultaneous_translation_residual": error,"labels":names,"draws":draw(rng,probs)})
        for case in guide_cases:
            level,arm,k,sorted_bands,stop = case
            g = ex.route(level); n = len(g["cells"])
            wire = math.exp(g["primitives"]*math.log1p(-2**-20))
            records,half_trace = laws[case]
            names,p = crosstable(records,n,all_sources["hot"],wire,stop)
            counts = draw(rng,p)
            readings = {}
            q = 2*math.pi*k/n
            for band, steps in records.items():
                r = summarize(names,counts,band)
                w = float(steps.sum())
                v = float((steps[2]-steps[0])/w) if w > 1e-13 else None
                if v is not None and not r["interval"][0]-1e-10 <= v <= r["interval"][1]+1e-10:
                    raise ArithmeticError("conditional direction excluded by finite-count bank")
                r.update({"predicted_velocity":v,"branch_probability_given_filter":w})
                if arm=="active" and band=="upper" and k:
                    derived = finite_mass(q,r["interval"])
                    r["finite_inertial_coefficient_interval"] = derived
                    if derived and not derived[0] <= math.tan(gamma) <= derived[1]:
                        raise ArithmeticError("independent standing-coin coefficient excluded")
                readings[band]=r
            tests.append({"N":n,"guide":arm,"kick":k,"frequency_sort":sorted_bands,"stop":stop,
                          "half_trace":half_trace,"labels":names,"draws":counts,"direction":readings})
        receipts.append({"seed":seed,"source_sign_donor_receiver_counts_2_4_4":src,
                         "support_and_payload":recoil,"last_crossings":tests})
    files=[HERE/n for n in ("DESIGN.md","__main__.py","instrument.py")]
    files += [HERE.parent/"native_energy_transfer/__main__.py",HERE.parent/"positive_branch/results.json",
              HERE.parents[1]/"row_30/native_record/routing.py",HERE.parents[1]/"row_30/native_record/receiver.py",
              HERE.parents[2]/"candidate.py",ROOT/"Lean/Geometry/MassShellKinematics.lean",
              ROOT/"model/candidate_laws/mamenas_visser/openwave/review_packets/particle_source_clock_research/THEOREM_CHAIN.md"]
    return {"schema":"oph.mv.closed-impulse.v1","trials_per_original_histogram":SHOTS,
            "simultaneous_direction_mean_family":FAMILY,"standing_gamma":gamma,
            "finite_inertial_coefficient_predictor":math.tan(gamma),"calibration":calibration,
            "cyclic_extension_test":twist(gamma),"sources":{str(f.relative_to(ROOT)):sha256(f.read_bytes()).hexdigest() for f in files},
            "labs":receipts,"grade":"Partial"}


def clean(obj):
    if isinstance(obj, dict):
        return {k:clean(v) for k,v in obj.items()}
    if isinstance(obj,(tuple,list)):
        return [clean(v) for v in obj]
    if isinstance(obj, (float,np.floating)):
        return round(float(obj),12) or 0.0
    if isinstance(obj,np.integer):
        return int(obj)
    return obj


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--write",action="store_true")
    data=(json.dumps(clean(run()),indent=2,allow_nan=False)+"\n").encode()
    target=HERE/"results.json"
    if p.parse_args().write:
        target.write_bytes(data)
    elif target.read_bytes()!=data:
        raise SystemExit("closed impulse receipt changed")
    print(sha256(data).hexdigest())
