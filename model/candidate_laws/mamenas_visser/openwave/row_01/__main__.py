"""Measure closed colourless triplet phase textures and source-sensitive native bookings."""
from collections import Counter
from itertools import pairwise
import math

import numpy as np
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import cell
from model.experiments.mamenas_visser.__main__ import overlap_records
from ..clock_readout import run_cli
from ..row_02.acquisition import histogram, projector
from ..row_29.__main__ import TRIPLES, booking

SHOTS, BOOK_SHOTS = 2**22, 2**17
SEEDS, STOPS = (731011, 731012), (0, 1, 30, 90)
COMPARISONS = 8192
PURE_ALPHA = .002 / COMPARISONS
MEAN_ERROR = math.sqrt(2*math.log(2*COMPARISONS/.008)/SHOTS)
ACTIVE = np.array([a+b-2*c > 0 for a, b, c in TRIPLES])


def cell_geometry():
    vertices = law.port_vectors()[0].copy()
    vertices /= np.linalg.norm(vertices, axis=1)[:, None]
    faces = [(a,b,c) if np.linalg.det(vertices[[a,b,c]]) > 0 else (a,c,b)
             for a,b,c in cell().faces()]
    return vertices, faces


def boundary(faces):
    edges = Counter()
    for a, b, c in faces:
        for i, j in pairwise((a,b,c,a)):
            edges[tuple(sorted((i,j)))] += 1 if i < j else -1
    return {k:v for k,v in edges.items() if v}


def stocks(vertices):
    spin = np.array([1j*law.hat(n) for n in vertices])
    positive = (spin@spin + spin)/2
    spinor = np.zeros((12,3,3), complex)
    for i,(x,y,z) in enumerate(vertices):
        spinor[i,:2,:2] = .5*np.array([[1+z, x-1j*y], [x+1j*y, 1-z]])
    blank = np.tile(projector(np.array([1.,0,0])), (12,1,1))
    return {"positive":positive, "negative":positive.conj(), "supplied_unit":spinor, "uniform":blank}


def spin_packet(projectors, faces, hemisphere, rng):
    purities = []
    for rho in projectors:
        purity = np.trace(rho@rho).real
        bank = histogram(rng, [(1+purity)/2, (1-purity)/2], SHOTS)["draws"]
        minus = bank[1]
        upper = float(beta.isf(PURE_ALPHA, minus+1, SHOTS-minus)) if minus < SHOTS else 1.
        purities.append({"counts":bank, "minus_upper":upper})
    faces_read = []
    for a,b,c in faces:
        z = np.trace(projectors[a] @ projectors[b] @ projectors[c])
        banks = {k:histogram(rng, [(1+t)/2, (1-t)/2], SHOTS)["draws"]
                 for k,t in (("X",z.real), ("Y",z.imag))}
        measured = complex(*((b[0]-b[1])/SHOTS for b in banks.values()))
        # 1-lambda_max <= 1-purity = 2*p_minus. Replacing each stock by
        # its leading ray changes a triple trace by <= sum of trace norms.
        radius = math.sqrt(2)*MEAN_ERROR + 4*sum(purities[i]["minus_upper"] for i in (a,b,c))
        interval = None
        if abs(measured) > radius:
            error = math.asin(radius/abs(measured))
            arg = np.angle(measured)
            if abs(arg)+error < math.pi:
                interval = [arg-error,arg+error]
        faces_read.append({"counts":banks, "phase_99":interval})

    def read(indices, closed):
        intervals = [faces_read[i]["phase_99"] for i in indices]
        if any(x is None for x in intervals):
            return {"turns_99":None, "integer":None}
        lo, hi = np.sum(intervals, axis=0)/math.tau
        choices = list(range(math.ceil(lo), math.floor(hi)+1)) if closed else []
        return {"turns_99":[lo,hi], "integer":choices[0] if len(choices) == 1 else None}

    return {"purity":purities, "faces":faces_read, "sphere":read(range(len(faces)), True),
            "hemisphere":read(hemisphere, False)}


def terminal_pointers(projectors, vertices, rng):
    records = []
    for p,n in enumerate(vertices):
        spin = 1j*law.hat(n)
        rho = projectors[p]
        # A separate copy of the fresh comparison stocks is commissioned locally;
        # only the complete eight-word booking is read. All four references are available.
        refs = {"linear":projector(n), "circular_plus":(spin@spin+spin)/2,
                "circular_minus":(spin@spin-spin)/2, "other_sector":law.SECTORS[1]/3}
        data = {}
        for name, ref in refs.items():
            left = np.pad(rho, ((0,3),(0,3))) if ref.shape==(6,6) else rho
            words, _ = booking(left, ref)
            counts = histogram(rng, words, SHOTS)["draws"]
            mean = np.sum(np.asarray(counts)[ACTIVE])/SHOTS
            data[name] = {"swap_words":counts, "active_99":[max(0.,mean-MEAN_ERROR/2),min(1.,mean+MEAN_ERROR/2)]}
        records.append(data)
    return records


def acquire(seed, vertices, faces, hemisphere):
    rng = np.random.default_rng(seed)
    texture = stocks(vertices)
    sweeps = sorted(law.LABELLING)
    releases, tape = {}, []
    for count in range(STOPS[-1]+1):
        if count in STOPS:
            arms = tuple(texture) if count == 0 else ("positive","negative")
            panel = {}
            for name in arms:
                panel[name] = spin_packet(texture[name], faces, hemisphere, rng)
                if name in ("positive","negative"):
                    panel[name]["pointers"] = terminal_pointers(texture[name], vertices, rng)
            releases[str(count)] = panel
        if count == STOPS[-1]:
            break
        a,b = sweeps[count % len(sweeps)]
        live = texture["positive"]
        bank = overlap_records(live[a], live[b], rng, BOOK_SHOTS)
        s = math.sqrt(bank["phi_estimate"])
        tape.append({"edge":[a,b], "swap":bank})
        u = law.seam_kraus((a,b),s)[0][:3,:3]
        for name in ("positive","negative"):
            rho = texture[name]
            rho[[a,b]] = u @ rho[[a,b]] @ u.conj().T
        if not np.allclose(texture["negative"], live.conj(), atol=4e-14, rtol=0):
            raise ArithmeticError("the prepared conjugate did not follow the same booking")
    return {"seed":seed, "public_tape":tape, "stops":releases}


def run():
    """Replay both observers and decode which closed and open records determine a winding."""
    vertices, faces = cell_geometry()
    hemisphere = [i for i,f in enumerate(faces) if vertices[list(f)].sum(axis=0) @ [.137,.309,.94] > 0]
    if boundary(faces) or not boundary([faces[i] for i in hemisphere]):
        raise ValueError("inconsistent orientation of the given surface")
    labs = [acquire(seed,vertices,faces,hemisphere) for seed in SEEDS]
    summary = []
    for lab in labs:
        stops = {k:{name:arm["sphere"]["integer"] for name,arm in words.items()} for k,words in lab["stops"].items()}
        if stops["0"] != {"positive":2,"negative":-2,"supplied_unit":1,"uniform":0}:
            raise ArithmeticError(f"launch charge calibration was unresolved: {stops['0']}")
        initial = lab["stops"]["0"]
        differences = {name:[] for name in initial["positive"]["pointers"][0]}
        for a,b in zip(initial["positive"]["pointers"],initial["negative"]["pointers"],strict=True):
            for name in a:
                l,r = a[name]["active_99"], b[name]["active_99"]
                differences[name].append([l[0]-r[1],l[1]-r[0]])
        envelope = {k:[min(x[0] for x in v), max(x[1] for x in v)] for k,v in differences.items()}
        summary.append({"seed":lab["seed"],"closed":stops,"unit_on_open_half":initial["supplied_unit"]["hemisphere"],
                        "opposite_winding_pointer_difference":envelope})
    return {"schema":"mv.openwave.01.face_holonomy.v1","seeds":SEEDS,"shots":SHOTS,
            "ordered_faces":faces, "open_half_indices":hemisphere,"book_word_order":TRIPLES,
            "single_signed_mean_99":MEAN_ERROR,"summary":summary,"labs":labs}


if __name__ == "__main__":
    run_cli(__file__, run)
