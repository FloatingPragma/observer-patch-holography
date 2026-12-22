"""Separate cap readouts and expose the same released specimens to the calibrated source meter."""
from collections import Counter
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from ...clock_readout import run_cli
from ...row_02.acquisition import histogram, projector
from ...row_20.comparison_green.instrument import meter, occupation, schedule
from ..__main__ import boundary, cell_geometry, stocks
from . import material as paired_material

N = 2**32
LIMIT = 16_384
SEEDS = (913001, 913002)
AGES = 512
SITES = (0, 1, 8, 3)
SIGNED_ERROR = math.sqrt(2 * math.log(2 * LIMIT / .008) / N)
TAPE = Path(__file__).resolve().parents[1] / "results.json"


def patches(vertices, faces):
    """Partition all twenty original faces, then sew each of two separate rims to a cap."""
    north = {i for i, point in enumerate(vertices) if point @ vertices[0] > 0}
    south = set(range(12)) - north
    if len(north) != 6 or len(south) != 6 or 3 not in south:
        raise ValueError("incorrect polar sets")
    mesh = list(faces)
    support = {}
    for name, sites, apex in (("north", north, 12), ("south", south, 13)):
        patch = [i for i, f in enumerate(faces) if set(f) <= sites]
        rim = boundary([faces[i] for i in patch])
        if len(patch) != 5 or len(rim) != 5 or any(abs(sign) != 1 for sign in rim.values()):
            raise ValueError("the split has an unexpected rim")
        cap = []
        for (a, b), sign in sorted(rim.items()):
            cap.append(len(mesh))
            mesh.append((b, a, apex) if sign == 1 else (a, b, apex))
        support[name + "_open"] = [(i, 1) for i in patch]
        support[name] = [(i, 1) for i in patch + cap]
    support["whole"] = [(i, 1) for i in range(20)]
    # Re-use the same cap frequencies with the opposite oriented boundary.
    belt = Counter(dict(support["whole"]))
    for name in ("north", "south"):
        belt.subtract(dict(support[name]))
    support["belt"] = sorted((i, s) for i, s in belt.items() if s)
    for name in ("whole", "north", "south", "belt"):
        oriented = [mesh[i] if sign == 1 else mesh[i][::-1] for i, sign in support[name]]
        if boundary(oriented):
            raise ValueError("closed support has exposed edges")
    return mesh, support


def split_read(rng, material, mesh, support):
    cap = np.array([2., 3., 5.])
    ref = projector(cap / np.linalg.norm(cap))
    rays = np.concatenate([material, [ref, ref]])
    purity, upper = [], []
    for rho in rays:
        value = np.trace(rho @ rho).real
        bank = histogram(rng, [(1 + value) / 2, (1 - value) / 2], N)["draws"]
        purity.append(bank)
        upper.append(float(beta.isf(.002 / LIMIT, bank[1] + 1, N - bank[1]))
                     if bank[1] < N else 1.)
    faces = []
    for ix in mesh:
        a, b, c = ix
        z = np.trace(rays[a] @ rays[b] @ rays[c])
        banks = [histogram(rng, [(1+t)/2, (1-t)/2], N)["draws"] for t in (z.real, z.imag)]
        reading = complex(*((yes-no)/N for yes, no in banks))
        radius = math.sqrt(2)*SIGNED_ERROR + 4*sum(upper[i] for i in ix)
        interval = None
        if abs(reading) > radius:
            delta = math.asin(radius/abs(reading))
            arg = np.angle(reading)
            if abs(arg) + delta < math.pi:
                interval = [arg-delta, arg+delta]
        faces.append({"XY": banks, "radians_99": interval})
    regions = {}
    for key, items in support.items():
        terms = [faces[i]["radians_99"] for i, _ in items]
        interval, resolved = None, None
        if all(term is not None for term in terms):
            oriented = [term if sign == 1 else [-term[1], -term[0]]
                        for term, (_, sign) in zip(terms, items, strict=True)]
            lo, hi = np.sum(oriented, axis=0) / math.tau
            interval = [lo, hi]
            if not key.endswith("_open") and math.ceil(lo) == math.floor(hi):
                resolved = math.ceil(lo)
        regions[key] = {"turns_99": interval, "resolved_integer": resolved}
    return {"self_swap": purity, "faces": faces, "regions": regions}


def physical_release(vertices, tape, commutator):
    """Use only published raw booking counts to set each free rotation."""
    material = stocks(vertices)["positive"].copy()
    for visit in tape:
        a, b = visit["edge"]
        words = visit["swap"]["swap_records"]
        aa, bb, ab = ((words[k]["yes"] - words[k]["no"]) / (words[k]["yes"] + words[k]["no"])
                      for k in ("aa", "bb", "ab"))
        s = math.sqrt(np.clip(aa + bb - 2*ab, 0., 2.))
        u = law.seam_kraus((a, b), s, commutator=commutator)[0][:3, :3]
        if np.max(abs(u.imag)) > 1e-13:
            raise ValueError("real conjugate release does not apply")
        material[[a, b]] = u @ material[[a, b]] @ u.conj().T
    return material


def probability_interval(successes):
    """Two-sided exact binomial interval with a shared error budget."""
    alpha = .008 / (2*LIMIT)
    lo = beta.ppf(alpha, successes, N+1-successes) if successes else 0.
    hi = beta.isf(alpha, successes+1, N-successes) if successes < N else 1.
    return [lo, hi]


def difference(a, b):
    return [a[0] - b[1], a[1] - b[0]]


def electric_read(rng, textures):
    board = cell()
    gain_readings = [histogram(rng, row[0], N)["draws"] for row in meter((0, 1))]
    gain = difference(*[probability_interval(row[1]) for row in gain_readings[::-1]])
    if gain[0] <= 0:
        raise ValueError("Coulomb clock sensitivity unresolved")
    p, _ = occupation(board, list(range(12)), AGES, schedule(board))
    materials = {k:np.pad(rho, ((0, 0), (0, 3), (0, 3))) for k, rho in textures.items()}
    blank = np.tile(projector(np.eye(6)[0]), (12, 1, 1))
    materials["blank"] = blank
    for site in (0, 3):
        standard = blank.copy()
        standard[site] = projector(np.eye(6)[3])
        materials[f"unit_at_{site}"] = standard

    arms = {}
    for name, rho in materials.items():
        # The specified ingress reads each actual source, then re-prepares its sharp-sector
        # ray. These pure sources have deterministic input sectors. The same unconditioned
        # linear first-moment rule holds for a mixed source, including correlated markers.
        incoming = np.trace(rho @ law.SECTORS[1], axis1=1, axis2=2).real
        ingress = [histogram(rng, [1-z, z], N)["draws"] for z in incoming]
        profile = p @ incoming
        clocks = {}
        blank_hand, full_hand = meter((0, 1))
        for site in SITES:
            local = profile[site]
            response = (1-local)*blank_hand[0] + local*full_hand[0]
            clocks[str(site)] = histogram(rng, response, N)["draws"]
        # The tested sources have zero or one sharp marker. A successful crossing is half
        # the current probability at the corresponding incoming end of the held edge.
        forward, back = profile[1]/2, profile[8]/2
        crossings = histogram(rng, [forward, back, 1-forward-back], N)["draws"]
        arms[name] = {"ingress_sector": ingress, "clocks": clocks, "edge_1_8": crossings}

    comparisons = {}
    for a, b in (("positive", "negative"), ("positive", "blank"), ("negative", "blank"),
                 ("unit_at_0", "unit_at_3")):
        clocks = {}
        for site in SITES:
            keys = [probability_interval(arms[k]["clocks"][str(site)][1]) for k in (a, b)]
            delta = difference(*keys)
            ratios = [d/g for d in delta for g in gain]
            clocks[str(site)] = [min(ratios)*AGES/60, max(ratios)*AGES/60]
        flow = []
        for k in (a, b):
            fore, back = [probability_interval(c) for c in arms[k]["edge_1_8"][:2]]
            flow.append(difference(fore, back))
        comparisons[f"{a}_minus_{b}"] = {"potentials_99": clocks,
                                          "outward_1_8_99": [x*AGES/30 for x in difference(*flow)]}
    return {"gain_dark_by_marker": gain_readings, "gain_99": gain,
            "arms": arms, "comparisons": comparisons}


def run():
    """Measure charge on separated winding supports, their connecting material and a Coulomb relay."""
    source = json.loads(TAPE.read_bytes())
    vertices, faces = cell_geometry()
    mesh, support = patches(vertices, faces)
    transfer = paired_material.terminal_populations()
    labs, summary = [], []
    for seed, lab in zip(SEEDS, source["labs"], strict=True):
        rng = np.random.default_rng(seed)
        panel = {}
        for name, visits, commutator in (("launch", 0, True), ("registered", 90, True),
                                          ("without_commutator", 90, False)):
            plus = physical_release(vertices, lab["public_tape"][:visits], commutator)
            textures = {"positive": plus, "negative": plus.conj()}
            for sign, material in textures.items():
                panel[name + "_" + sign] = split_read(rng, material, mesh, support)
            if name == "registered":
                electric = electric_read(rng, textures)
        panel["blank"] = split_read(rng, stocks(vertices)["uniform"], mesh, support)
        material_split = paired_material.acquire(seed + 20, vertices, faces, transfer)
        labs.append({"seed": seed, "tape_seed": lab["seed"], "winding": panel,
                     "electric": electric, "material_split": material_split})
        summary.append({"seed": seed,
                        "winding": {k:v["regions"] for k, v in panel.items()},
                        "electric": electric["comparisons"], "material_split": material_split["summary"]})
    return {"schema": "oph.mv.row01.separated_caps.v1", "tape_sha256": sha256(TAPE.read_bytes()).hexdigest(),
            "trials_per_bank": N, "comparison_allowance": LIMIT, "oriented_faces": mesh,
            "supports": support, "summary": summary, "labs": labs}


if __name__ == "__main__":
    run_cli(__file__, run)
