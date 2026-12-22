"""Cross two source interventions with independent loop, open path and charge receivers."""
from itertools import pairwise
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser.__main__ import overlap_records
from ..clock_readout import run_cli, signed_error
from ..observer_metrology.charge import balance
from ..row_01.__main__ import BOOK_SHOTS, cell_geometry, stocks
from ..row_02.acquisition import histogram

SEEDS = (731121, 731122)
SHOTS = 2**22
QUAD_BUDGET = 8192
REFERENCE_SHIFT = math.pi/3


def rim(centre, faces):
    edges = {}
    for face in faces:
        if centre in face:
            i = face.index(centre)
            edges[face[(i+1) % 3]] = face[(i+2) % 3]
    path = [min(edges)]
    while len(path) < len(edges):
        path.append(edges[path[-1]])
    if len(set(path)) != 5 or edges[path[-1]] != path[0]:
        raise ValueError("expected one oriented pentagonal link of the central port")
    return path


def read_complex(z, rng):
    quadratures = {}
    for axis, value in (("real", z.real), ("imag", z.imag)):
        counts = histogram(rng, [(1+value)/2, (1-value)/2], SHOTS)["draws"]
        centre = (counts[0]-counts[1])/SHOTS
        width = signed_error(SHOTS, QUAD_BUDGET)
        quadratures[axis] = {"counts":counts, "interval":[max(-1.,centre-width), min(1.,centre+width)]}
    return quadratures


def path_amplitudes(projectors):
    word = np.eye(3, dtype=complex)
    for P in projectors:
        word = word @ P
    return {"loop": np.trace(word), "open": word[0,0], "open_shifted": word[0,0]*np.exp(1j*REFERENCE_SHIFT)}


def acquire(centre, path, textures, rng):
    arms = {key: textures[key][path].astype(complex) for key in ("positive","negative","uniform")}
    tapes = {"radial":[], "uniform":[]}
    stops = {}
    seams = list(pairwise([*path, path[0]]))
    for tick in range(6):
        if tick in (0,1,5):
            panels = {}
            for name, port_projectors in arms.items():
                means = path_amplitudes(port_projectors)
                panels[name] = {}
                for bit in (0,1):
                    caught = histogram(rng, [1-bit,bit], SHOTS)["draws"]
                    charge = balance.read((bit,), (0,0,1), "distributed", rng)
                    panels[name][str(bit)] = {"sector_counts":caught, "rotor":charge,
                                             "phase_readers":{k:read_complex(v,rng) for k,v in means.items()}}
            stops[str(tick)] = panels
        if tick == 5:
            break
        native_edge = tuple(sorted(seams[tick]))
        j = (tick+1) % 5
        for leader, names, tape in (("positive",("positive","negative"),"radial"),
                                    ("uniform",("uniform",),"uniform")):
            live = arms[leader]
            bank = overlap_records(live[tick], live[j], rng, BOOK_SHOTS)
            tapes[tape].append({"edge":native_edge,"swap":bank})
            u = law.seam_kraus(native_edge, math.sqrt(bank["phi_estimate"]))[0][:3,:3]
            for name in names:
                local = arms[name]
                local[[tick,j]] = u @ local[[tick,j]] @ u.conj().T
    return {"centre":centre, "rim":path, "tapes":tapes, "stops":stops}


def run():
    vertices, faces = cell_geometry()
    textures = stocks(vertices)
    labs = []
    arms = {str(bit):[] for bit in (0,1)}
    launch = {name:[] for name in ("positive","negative","uniform")}
    held = {name:[] for name in launch}
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        unit = balance.read((1,), (0,0,0), "distributed", rng)
        records = [acquire(c, rim(c, faces), textures, rng) for c in range(12)]
        for record in records:
            for tick,panel in record["stops"].items():
                for name,charges in panel.items():
                    for bit,x in charges.items():
                        value = balance.in_units(x["rotor"],unit)
                        x["charge_units"] = value
                        arms[bit].append(value["momentum"][1:])
                        loop = x["phase_readers"]["loop"]["real"]["interval"]
                        (launch if tick=="0" else held)[name].append(loop)
        labs.append({"seed":seed,"unit":unit,"records":records})

    def envelope(r):
        return {k:[min(v[0] for v in vals), max(v[1] for v in vals)] for k,vals in r.items()}

    return {"schema":"mv.openwave.12.rim_and_central_charge.v1","summary":envelope(arms),"quadrature_shots":SHOTS,
            "mechanical_shots":balance.SHOTS, "reference_shift":REFERENCE_SHIFT,"labs":labs,
            "charge_intervals":envelope(arms), "launch_real_loop":envelope(launch), "held_real_loop":envelope(held)}


if __name__ == "__main__":
    run_cli(__file__, run)
