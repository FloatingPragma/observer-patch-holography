"""Acquire public detector banks on the two published Mamenas–Visser words."""
import argparse
import gzip
import hashlib
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_01.__main__ import cell_geometry, stocks
from .headline import HERE, same_readout, summarize


ROW = HERE.parent
STATIONS = (910401, 910402)
CONTROL_STOPS = (0, 20, 21, 22, 28, 29, 30, 90)
REGULAR_SHOTS = 2**27
FINE_COMPONENT_SHOTS = 2**40
SELF_SWAP_SHOTS = 2**24
ARM_ID = {"native_plus": 1, "native_minus": 2, "without_commutator": 3,
          "supplied_unit": 4, "uniform_linear": 5, "fresh_full": 6, "fresh_cut": 7}
SPIN = np.array([1j*law.hat(a) for a in np.eye(3)])
SPIN_SQUARED = SPIN@SPIN
ANALYSERS = np.stack(((SPIN_SQUARED+SPIN)/2, np.eye(3)-SPIN_SQUARED,
                      (SPIN_SQUARED-SPIN)/2),axis=1)


def binary(rng, mean, trials):
    if not -1-1e-12 <= mean <= 1+1e-12:
        raise ArithmeticError("signed expectation outside the detector range")
    plus = int(rng.binomial(trials, np.clip((1+mean)/2, 0., 1.)))
    return [plus, trials-plus]


def acquire_station(source, faces, word, tick, arm, station):
    rng = np.random.default_rng(np.random.SeedSequence([station,word,tick,ARM_ID[arm]]))
    shots = FINE_COMPONENT_SHOTS if arm.startswith("native") and 22 <= tick <= 28 else REGULAR_SHOTS
    probabilities = np.einsum("nij,doji->ndo",source,ANALYSERS)
    if abs(probabilities.imag).max() > 1e-12 or probabilities.real.min() < -1e-12:
        raise ArithmeticError("invalid qutrit component probabilities")
    probabilities = np.clip(probabilities.real,0.,1.)
    probabilities /= probabilities.sum(-1,keepdims=True)
    spin = [[rng.multinomial(shots,p).tolist() for p in triad] for triad in probabilities]
    purity = np.trace(source@source, axis1=1, axis2=2).real
    swap = [binary(rng,t,SELF_SWAP_SHOTS) for t in purity]
    cyclic = []
    for i,j,k in faces:
        z = np.trace(source[i]@source[j]@source[k])
        cyclic.append([binary(rng,z.real,REGULAR_SHOTS),binary(rng,z.imag,REGULAR_SHOTS)])
    return {"word":word, "visit":tick, "arm":arm, "station":station,
            "spin":spin, "self_swap":swap, "cyclic":cyclic}


def rotation_from_word(visit, commutator):
    counts = visit["swap"]["swap_records"]
    aa,bb,ab = [(counts[k]["yes"]-counts[k]["no"])/(counts[k]["yes"]+counts[k]["no"])
                for k in ("aa","bb","ab")]
    contrast = math.sqrt(np.clip(aa+bb-2*ab,0.,2.))
    rotation = law.seam_kraus(tuple(visit["edge"]),contrast,commutator=commutator)[0][:3,:3]
    proper = np.allclose(rotation.real.T@rotation.real,np.eye(3),atol=1e-13,rtol=0)
    if abs(rotation.imag).max() > 1e-13 or not proper or abs(np.linalg.det(rotation.real)-1) > 1e-13:
        raise ArithmeticError("real first-triplet rotation required")
    return rotation


def acquire():
    source_file = ROW/"results.json"
    archive = json.loads(source_file.read_text())
    vertices, faces = cell_geometry()
    if archive["ordered_faces"] != [list(f) for f in faces]:
        raise ValueError("face orientation differs from the archived instrument")
    prepared = stocks(vertices)
    packets = []
    for lab in archive["labs"]:
        word = lab["seed"]
        tape = lab["public_tape"]
        if len(tape) != 90:
            raise ValueError("the archived word is incomplete")
        native, changed = prepared["positive"].copy(), prepared["positive"].copy()
        for tick in range(len(tape)+1):
            panel = {"native_plus":native}
            if tick in CONTROL_STOPS:
                panel.update(native_minus=native.conj(),without_commutator=changed)
            if tick == 0:
                panel.update(supplied_unit=prepared["supplied_unit"],uniform_linear=prepared["uniform"])
            for arm, source in panel.items():
                for station in STATIONS:
                    packets.append(acquire_station(source,faces,word,tick,arm,station))
            if tick == len(tape):
                break
            visit = tape[tick]
            endpoints = visit["edge"]
            for material, commutator in ((native,True),(changed,False)):
                u = rotation_from_word(visit,commutator)
                material[endpoints] = u@material[endpoints]@u.conj().T
    return {"schema":"mv-ow01-axis-and-cycle-v1", "source_sha256":hashlib.sha256(source_file.read_bytes()).hexdigest(),
            "faces":archive["ordered_faces"], "open_cap":archive["open_half_indices"], "packets":packets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the acquired development record")
    args = parser.parse_args()
    banks = acquire()
    raw = json.dumps(banks,separators=(",",":")).encode()
    results = summarize(banks)
    if args.write:
        (HERE/"counts.json.gz").write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))
        (HERE/"results.json").write_text(json.dumps(results,indent=2)+"\n")
    elif (gzip.decompress((HERE/"counts.json.gz").read_bytes()) != raw or
          not same_readout(results,json.loads((HERE/"results.json").read_text()))):
        raise SystemExit("source replay differs from the published banks or decoding")
    print(len(results["readings"]), "station releases", results["trials"])


if __name__ == "__main__":
    main()
