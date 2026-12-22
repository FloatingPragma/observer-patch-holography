"""Measure the three positive-band minima and a complete all-starts frequency readout."""
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.experiments.mamenas_visser_family_measurements.electron_prediction.cyclic_service import __main__ as original, detectors
from model.experiments.mamenas_visser_family_measurements.rest_mass.__main__ import returning_wave
from ..clock_readout import run_cli, signed_error
from ..row_02.acquisition import histogram

BASE = Path(original.__file__).parent
SEEDS, SHOTS, TIMES, BUDGET = (731111,731112), 2**22, 2**17, 4096


def reconstruct(receipt):
    census = original.CENSUS.read_bytes()
    if sha256(census).hexdigest() != receipt["census_sha256"]:
        raise ValueError("different sphere source")
    rng = np.random.default_rng(original.SEED)
    geometry = detectors.sphere_sources(json.loads(census))
    stocks = {n:detectors.book(math.sqrt(2)/n,rng) for n in original.MESHES}
    out = {}
    for name,g in geometry.items():
        a,stock = detectors.selector(g["phase"],rng)
        old = receipt["runs"][name]
        if stock["minus_aa_bb_ab"] != old["selector_stock"]["minus_aa_bb_ab"]:
            raise ValueError("different selector booking")
        arms = {}
        for mesh,book in stocks.items():
            if book["minus_aa_bb_ab"] != receipt["stock_bookings"][str(mesh)]["minus_aa_bb_ab"]:
                raise ValueError("different material booking")
            service = detectors.gate(book["contrast"])
            z = detectors.returns(a, service)
            axis = Rotation.from_matrix(service).as_rotvec()
            u = np.exp(-1j*np.linalg.norm(axis))
            if not np.allclose(z, 1+abs(a)**2*(u-1), atol=2e-12, rtol=0):
                raise ValueError("literal nine-dimensional service disagrees with addressed returns")
            arms[mesh] = (z,u,old["meshes"][str(mesh)]["labs"])
        out[name] = (abs(a)**2,arms)
    return out


def fourier_power(z, length, *, unitary=False):
    """Unconditioned phase-estimation probabilities for a single surviving amplitude z."""
    time = np.arange(length)
    history = np.exp(1j*np.angle(z)*time) if unitary else z**time
    amplitude = np.fft.fft(history)/length
    return abs(amplitude)**2


def coarse_spectrum(power, sector):
    return np.bincount(sector, weights=power, minlength=3)


def frequency_read(p, u, z, original_lab, mesh, rng):
    signed = np.array([-v["standing"]["value"]/mesh for v in original_lab["spectra"]])
    fourier_angles = 2*np.pi*np.fft.fftfreq(TIMES)
    separation = abs(np.angle(np.exp(1j*(fourier_angles[:,None]-signed))))
    sectors = separation.argmin(axis=1)
    shared = [coarse_spectrum(fourier_power(v,TIMES,unitary=True),sectors) for v in (1.,u)]
    measurements = {}
    pilots = np.asarray(original_lab["tag_reference_counts"])
    half = signed_error(int(pilots.sum()), BUDGET)/2
    weights = pilots/pilots.sum()
    ceiling = (1+max(weights)-min(weights)+2*half)/3
    for name in ("deferred","every_turn"):
        banks = []
        for j in range(3):
            if name == "deferred":
                bins = (1-p[j])*shared[0]+p[j]*shared[1]
                refusal = 0.
            else:
                bins = coarse_spectrum(fourier_power(z[j],TIMES),sectors)
                refusal = 1-bins.sum()
            counts = histogram(rng,[*bins,refusal],SHOTS)["draws"]
            banks.append(counts)
        success = sum(banks[j][j] for j in range(3))/(3*SHOTS)
        width = signed_error(3*SHOTS,BUDGET)/2
        measurements[name] = {"three_tag_bins_then_refusal":banks,
                              "correct_per_start_99":[success-width,success+width]}
    return {"deferred_best_possible_upper":ceiling, "selector_counts":pilots.tolist(),
            "folded_frequency_bin_sizes":np.bincount(sectors,minlength=3).tolist(), "observed":measurements}


def shell_trial(z, gap_band, mesh, rng):
    gap = np.asarray(gap_band)/mesh
    if not (0 < gap[0] <= gap[1] < np.pi/4):
        raise ValueError("standing energy failed the positive-coefficient criterion")
    coin = np.diag([z,z.conjugate()])/abs(z)
    length = 32*mesh
    grid = np.arange(-length//4+1,length//4+1)
    held = {0,-1,1,-length//8,length//8}
    reads, max_error = {}, 0.
    for m in grid:
        q = 2*np.pi*m/length
        pair = returning_wave(coin,q,True)
        trace = float(np.trace(pair).real/2)
        y = (1-trace)/2
        g = abs(np.angle(z))
        max_error = max(max_error,abs(y - (math.sin(g)**2 + math.cos(2*g)*math.sin(q)**2)))
        if m in held:
            s = abs(z)**4
            bank = histogram(rng,[s*(1+trace)/2,s*(1-trace)/2,1-s],SHOTS)["draws"]
            accepted = bank[0]+bank[1]
            inferred = bank[1]/accepted
            err = signed_error(accepted,BUDGET)/2
            interval = [max(0.,inferred-err),min(1.,inferred+err)]
            bounds = [(1-math.cos(2*h)*math.cos(2*q))/2 for h in gap]
            if max(min(bounds),interval[0]) > min(max(bounds),interval[1]):
                raise ArithmeticError("moving counts miss the independent standing-gap forecast")
            reads[str(m)] = {"counts":bank,"sin2_energy_99":interval,"predicted":sorted(bounds)}
    if max_error>5e-14:
        raise ArithmeticError("the compiled guide violates its finite phase shell")
    return {"standing_per_tick_99":gap.tolist(), "kinetic_coefficient_99":np.cos(2*gap[::-1]).tolist(),
            "held":reads, "spatial_modes":len(grid), "all_mode_trace_max_error":max_error}


def run():
    raw = (BASE/"results.json").read_bytes()
    receipt = json.loads(raw)
    stock = reconstruct(receipt)
    labs = []
    for index,seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        cases = {}
        for name,(p,meshes) in stock.items():
            for mesh,(z,u,old) in meshes.items():
                lab = old[index]
                roles = lab["daughter"]["role_by_outdegree"]
                spectra = lab["spectra"]
                rows = [shell_trial(z[j],spectra[j]["standing"]["interval"],mesh,rng) for j in roles]
                gaps = np.array([r["standing_per_tick_99"] for r in rows])
                if np.any(gaps[:-1,1] >= gaps[1:,0]):
                    raise ArithmeticError("the three positive minima overlap")
                values = [spectra[j]["moving"][0] for j in roles]
                ratios = {rank:[v["mass"]/values[0]["mass"],v["interval"][0]/values[0]["interval"][1],
                                v["interval"][1]/values[0]["interval"][0]]
                          for rank,v in zip(("middle/light","upper/light"),values[1:],strict=True)}
                rec = {"roles":roles,"bands":rows,"recoil_ratios":ratios}
                if mesh==64:
                    rec["one_frequency_read"] = frequency_read(p,u,z,lab,mesh,rng)
                cases[name+"/"+str(mesh)] = rec
        labs.append({"seed":seed,"cases":cases})
    summary = [{name:{"recoil_ratios":case["recoil_ratios"], "number_of_positive_minima":len(case["bands"]),
                      "one_read":{k:v["correct_per_start_99"] for k,v in case.get("one_frequency_read",{}).get("observed",{}).items()}}
                for name,case in lab["cases"].items()} for lab in labs]
    return {"schema":"mv.openwave.11.positive_band_minima.v1","frequency_times":TIMES,"summary":summary,
            "native_basis":"one even sublattice, three charged return addresses, one positive band each",
            "original_sha256":sha256(raw).hexdigest(),"shots":SHOTS,"labs":labs}


if __name__ == "__main__":
    run_cli(__file__, run)
