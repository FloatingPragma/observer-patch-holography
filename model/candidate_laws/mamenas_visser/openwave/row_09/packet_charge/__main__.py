"""Interrogate the charge received on recapture and bound the packet's total mass."""

from collections import defaultdict
from itertools import product
import json
import math
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...clock_readout import run_cli
from ..product_intertwiner.__main__ import two_state_step
from ..recapture.__main__ import CHARTS, ROOT, Service, detector, digest, source

HERE = Path(__file__).resolve().parent
DESIGN_SHA = "70d02bcc670811e080feee353981e364ffd954ed5763afa00e6241f112304e17"
SHOTS, PHI = 2**26, math.pi/3
SEEDS = (909301, 909302)
# (incoming low-tag charge, final middle-tag charge, replace bath by vacuum).
ARMS = {"original": (-1, -1, False), "positive": (-1, 0, False),
        "negative": (0, -1, False), "removed": (-1, -1, True)}


def echo(service, charges, reverse, y_axis):
    low, middle, removed = charges
    result = defaultdict(float)
    for (flag, tag, mode), p in service.outcomes(2, 0, 192).items():
        if not p:
            continue
        donor = flag+str(tag)
        if flag == "R":
            result[f"{donor} - {mode} -"] += p
            continue
        for (out, end, residual), weight in service.outcomes(1, 0 if removed else mode, 192).items():
            if not weight:
                continue
            key = f"{donor} {out}{end} {residual}"
            if out == "R":
                result[key+" -"] += p*weight
                continue
            transfer = (middle-low) if end == 2 else 0
            angle = (-PHI if reverse else PHI)*transfer
            quadrature = math.sin(angle) if y_axis else math.cos(angle)
            for sign, value in (("+", 1), ("-", -1)):
                result[key+" "+sign] += p*weight*(1+value*quadrature)/2
    if abs(sum(result.values())-1) > 1e-8:
        raise ArithmeticError("incomplete order interferometer")
    return dict(sorted(result.items()))


def observed_charge(tables):
    phases = []
    for direction in ("forward", "reverse"):
        values, radii = [], []
        for axis in ("X", "Y"):
            counts = tables[direction+"/"+axis]["draws"]
            counts = [counts["K1 K2 0 +"], counts["K1 K2 0 -"]]
            n = sum(counts)
            values.append((counts[0]-counts[1])/n)
            radii.append(math.sqrt(2*math.log(2*1024/.01)/n))
        theta = math.atan2(values[1], values[0])
        error = math.asin(math.hypot(*radii)/math.hypot(*values))
        if abs(theta)+error >= math.pi:
            raise ValueError("charge winding unresolved")
        phases.append((theta, error))
    value = (phases[0][0]-phases[1][0])/(2*PHI)
    radius = (phases[0][1]+phases[1][1])/(2*PHI)
    return {"value": value, "interval_99": [value-radius, value+radius]}


def charged_standard(lab, tag, sign):
    r = lab["charge_spin"][tag][str(sign)]
    def phase(orientation):
        bank = r[orientation]["positive_negative_refused_X_Y"]
        x, y = (row[0]-row[1] for row in bank)
        for row in bank:
            if sum(row) != 2**38:
                raise ValueError("incomplete charged clock-bank exposure")
        return math.atan2(y, x)
    estimate = (phase("clockwise")-phase("anticlockwise"))/(2*PHI)
    if abs(estimate-r["charge"]) > 1e-10:
        raise ValueError("the charged tag phase differs from its original signs")
    return [estimate-r["charge_radius"], estimate+r["charge_radius"]]


def energy_bounds(charged, capture, chart, i):
    lab = charged["runs"][chart]["meshes"]["64"]["labs"][i]
    ref_lab = charged["runs"]["L12"]["meshes"]["64"]["labs"][i]
    # This moving standard was fixed independently by the original daughter graph.
    order = ref_lab["daughter"]["role_by_outdegree"]
    if order != [1, 2, 0] or lab["daughter"]["role_by_outdegree"] != order:
        raise ValueError("unresolved source/anchor identity")
    ref = ref_lab["spectra"][order[1]]["moving"][0]["interval"]
    energy = capture["calibration"][chart][i]["conserving_donor_interval"]
    scale = charged["physical_inputs"]["middle_role_mass_MeV_c2"]
    standard_error = charged["physical_inputs"]["standard_uncertainty"]
    upper_energy_in_reference_units = energy[1]/ref[0]
    return {"calorimeter_energy": energy, "independent_L12_moving_anchor": ref,
            "mass_upper_MeV_c2_at_central_anchor": upper_energy_in_reference_units*scale,
            "anchor_one_sigma_on_upper": upper_energy_in_reference_units*standard_error,
            "energy_over_same_chart_charged_mass": {
                name: [energy[0]/r[1], energy[1]/r[0]]
                for name, tag in zip(("lowest","middle","highest"), order, strict=True)
                for r in [lab["spectra"][tag]["moving"][0]["interval"]]}}


def completion(z, energy, coefficient, charge, moving):
    """Single identifiable packet; spectator with reversible charge and momentum deposits."""
    # Support states carry (+E/2, 0), (-E/2, 0), (+E/2, -1), (-E/2, -1).
    labels = list(product(range(2), range(2), range(4)))
    idx = {x: i for i, x in enumerate(labels)}
    indices = [idx[(0, 0, 0)], idx[(1, 1, 2*charge+int(moving))]]
    embed = np.eye(len(labels), dtype=complex)[:, indices]
    free = np.array([z[(2, 1)[tag]]*np.exp(-1j*n*energy/detector.MESH) for tag,n,s in labels])
    vertex = np.zeros((len(labels), len(labels)))
    i, j = indices
    vertex[i,j] = vertex[j,i] = coefficient
    step = expm(-1j*vertex/detector.MESH) @ np.diag(free)
    original, loss = two_state_step(z, energy, coefficient)
    packet_momentum = energy if moving else 0.
    mass = 0. if moving else energy
    support_energy = math.hypot(1, energy/2)
    tag_energy = detector.energies(z)
    charges = np.array([-1+charge*n-s//2 for tag,n,s in labels])
    momenta = np.array([n*packet_momentum+(-1)**(s%2)*energy/2 for tag,n,s in labels])
    energies = np.array([tag_energy[(2,1)[tag]]+n*energy+support_energy for tag,n,s in labels])
    charge_without_support = np.array([-1+charge*n for tag,n,s in labels])
    def comm(values):
        return float(np.max(abs((values[:,None]-values[None,:])*step)))
    def residual(x):
        return float(np.max(abs(x)))
    checks = {"step_intertwines": residual(step@embed-embed@original),
              "loss_intertwines": residual(np.diag(np.sqrt(np.maximum(0,1-abs(free)**2)))@embed
                                           -embed@np.diag(np.sqrt(loss))),
              "energy_commutator": comm(energies), "charge_commutator": comm(charges),
              "momentum_commutator": comm(momenta),
              "packet_shell": abs(energy**2-mass**2-packet_momentum**2)}
    # A fresh lowest probe after no emission or after the vacuum replacement
    # sees the same dark branch, including when the untouched support kept a mark.
    for support in {0, 2*charge+int(moving)}:
        empty = np.eye(len(labels))[:,idx[(1,0,support)]]
        checks[f"empty_probe_with_support_{support}"] = residual(step@empty-z[1]*empty)
    for name,(low,middle,_) in ARMS.items():
        for sign in (1, -1):
            op = np.diag([np.exp(1j*sign*PHI*(middle,low)[tag]) for tag,n,s in labels])
            small = np.diag(np.exp(1j*sign*PHI*np.array([middle,low])))
            checks[f"charged_tag_loop_{name}_{sign}"] = residual(op@embed-embed@small)
    if max(checks.values()) > 2e-10:
        raise ArithmeticError("completion breaks an observer branch or conserved total")
    omitted = comm(charge_without_support)
    if charge and omitted < 1e-5:
        raise ArithmeticError("the compensating support should be necessary")
    return {"one_packet_energy":energy, "one_packet_mass":mass,
            "one_packet_momentum":packet_momentum, "one_packet_charge":charge,
            "coincident_support_charge":-charge, "support_delta_momentum":-packet_momentum,
            "support_initial_momentum":energy/2, "support_energy_before_after":support_energy,
            "packet_only_flux_Y_if_directly_coupled":math.sin(PHI*charge),
            "charge_commutator_if_support_omitted":omitted, "residuals":checks}


def run():
    """Rebuild the booked source and test the transferred charge of the same emitted packet."""
    if digest(HERE/"DESIGN.md") != DESIGN_SHA:
        raise ValueError("changed order-interference protocol")
    capture_path = HERE.parent/"recapture/results.json"
    capture = json.loads(capture_path.read_bytes())
    charged = json.loads(source.PRIOR.read_bytes())
    returns = source.source_words(charged)
    rngs = [np.random.default_rng(s) for s in SEEDS]
    charts, summary = {}, {}
    for chart in CHARTS:
        z = returns[chart]
        menu, _ = detector.mode_menu(z, source.source.OMEGA, True)
        service = Service(z, menu)
        if service.edges[2,0] != {(1,capture["line_by_chart"][chart])}:
            raise ValueError("changed identity of the retained packet")
        energy = float(menu[capture["line_by_chart"][chart]])
        countermodels = {name:completion(z,energy,detector.G/np.sqrt(len(menu)-1),q,moving)
                         for name,q,moving in (("light_neutral",0,True),("heavy_neutral",0,False),
                                              ("light_charged",1,True),("heavy_charged",1,False))}
        labs = []
        for i,rng in enumerate(rngs):
            arms = {}
            old_lab = charged["runs"][chart]["meshes"]["64"]["labs"][i]
            for name,settings in ARMS.items():
                tables = {}
                for direction,axis in product(("forward","reverse"),("X","Y")):
                    p = echo(service,settings,direction=="reverse",axis=="Y")
                    keys = list(p)
                    weights = np.asarray(list(p.values()))
                    draws = rng.multinomial(SHOTS, weights/weights.sum())
                    tables[direction+"/"+axis] = {"draws":dict(zip(keys,draws,strict=True)),
                                                  "computed":p}
                capture_p = sum(p for k,p in tables["forward/X"]["computed"].items()
                                if k.startswith("K1 K2 0 "))
                expected = 0. if settings[2] else capture["panels"][
                    f"{chart}/{chart}/{chart}/192/retained"]["events"]["first_up"]["p"]
                if abs(capture_p-expected)>1e-8:
                    raise ArithmeticError("changed probability of same-packet recapture")
                low = charged_standard(old_lab,1,settings[0])
                high = charged_standard(old_lab,2,settings[1])
                predicted = [high[0]-low[1], high[1]-low[0]]
                q = observed_charge(tables) if capture_p else None
                if q:
                    lo,hi = q["interval_99"]
                    target = settings[1]-settings[0]
                    if not (lo <= target <= hi and lo <= predicted[1] and predicted[0] <= hi
                            and hi-lo < 0.2):
                        raise ArithmeticError("charge-transfer sign unresolved")
                arms[name] = {"computed_recapture_p":capture_p, "receiver_charge_change":q,
                              "independent_charged_loop_prediction":predicted,
                              "raw_order_banks":tables}
            labs.append({"mass_bound":energy_bounds(charged,capture,chart,i), "arms":arms})
        charts[chart] = {"labs":labs, "single_packet_completions":countermodels}
        summary[chart] = [{"mass_upper_MeV_c2":r["mass_bound"]["mass_upper_MeV_c2_at_central_anchor"],
                           "transfer_charge":r["arms"]["original"]["receiver_charge_change"]}
                          for r in labs]
    paths = [HERE/"DESIGN.md",HERE/"__main__.py",source.PRIOR,source.cyclic.CENSUS,
             capture_path,HERE.parent/"recapture/__main__.py",Path(source.__file__),
             Path(detector.__file__),HERE.parent/"product_intertwiner/__main__.py"]
    return {"schema":"oph.mv.aggregate_packet_charge.v1","shots_per_bank":SHOTS,"pcg64_seeds":SEEDS,
            "inputs":{str(p.relative_to(ROOT)):digest(p) for p in paths},
            "execution":"Finite observer channels and seeded draws; historical charge and mass calibrations.",
            "summary":summary,"charts":charts}


if __name__ == "__main__":
    run_cli(__file__,run)
