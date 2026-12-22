"""Continue exactly the released +1 source, including a separation and reunion."""
import argparse
import gzip
import json

import numpy as np

from model.experiments.mamenas_visser.__main__ import overlap_records
from model.candidate_laws.mamenas_visser.openwave.row_01.separated_caps.__main__ import patches
from .headline import HERE, same_readout
from .measure import (ANALYSERS, ARM_ID, REGULAR_SHOTS, ROW, STATIONS, acquire_station,
                      cell_geometry, law, rotation_from_word, stocks)
from .retention_headline import read_release


def advance(material, visit):
    u = rotation_from_word(visit,True)
    endpoints = visit["edge"]
    material[endpoints] = u@material[endpoints]@u.conj().T


def run():
    archive = json.loads((ROW/"results.json").read_text())
    vertices, faces = cell_geometry()
    mesh, regions = patches(vertices,faces)
    north = {i for i,n in enumerate(vertices) if n@vertices[0]>0}
    direction = np.array([2.,3.,5.])/np.sqrt(38.)
    circ = 1j*law.hat(direction)
    cap_ray = (circ@circ+circ)/2
    cap_probs = np.einsum("ij,doji->do",cap_ray,ANALYSERS).real
    cap_probs = cap_probs/cap_probs.sum(-1,keepdims=True)
    opportunities = sorted(law.LABELLING)
    packets, schedules = [], []
    for seed, lab in zip((910421,910422),archive["labs"],strict=True):
        word = lab["seed"]
        release = stocks(vertices)["positive"].copy()
        for visit in lab["public_tape"]:
            advance(release,visit)
        for arm in ("fresh_full","fresh_cut"):
            rng = np.random.default_rng(np.random.SeedSequence([seed,ARM_ID[arm]]))
            material = release.copy()
            tape = []
            for tick in range(91):
                for station in STATIONS:
                    p = acquire_station(material,faces,word,tick,arm,station)
                    if arm=="fresh_cut" and tick in (0,30,60,90):
                        cap_rng = np.random.default_rng(np.random.SeedSequence([station,word,tick,100]))
                        p["cap_spin"] = [[cap_rng.multinomial(REGULAR_SHOTS,pr).tolist()
                                          for pr in cap_probs] for _ in range(2)]
                    packets.append(p)
                if tick == 90:
                    break
                a,b = opportunities[tick%len(opportunities)]
                counts = None
                if arm=="fresh_full" or tick>=30 or (a in north)==(b in north):
                    bank = overlap_records(material[a],material[b],rng,2**17)
                    counts = {k:{label:record[label] for label in ("yes","no")}
                              for k,record in bank["swap_records"].items()}
                    advance(material,{"edge":[a,b],"swap":{"swap_records":counts}})
                tape.append({"edge":[a,b],"counts":counts})
            schedules.append({"word":word,"arm":arm,"setting_seed":seed,"opportunities":tape})
    closed_regions = {k:v for k,v in regions.items() if not k.endswith("_open")}
    return {"schema":"mv-ow01-winding-retention-v1","faces":archive["ordered_faces"],
            "open_cap":archive["open_half_indices"],"north_ports":sorted(north),"mesh":mesh,
            "regions":closed_regions,"schedules":schedules,"packets":packets}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    data = run()
    raw = json.dumps(data,separators=(",",":")).encode()
    output = read_release(data)
    if args.write:
        (HERE/"retention_counts.json.gz").write_bytes(gzip.compress(raw,compresslevel=9,mtime=0))
        (HERE/"retention_results.json").write_text(json.dumps(output,indent=2)+"\n")
    elif (gzip.decompress((HERE/"retention_counts.json.gz").read_bytes()) != raw or
          not same_readout(output,json.loads((HERE/"retention_results.json").read_text()))):
        raise SystemExit("continuation differs from the shipped draws")
    print(len(output["readings"]),"station releases",output["combined_bound_count"],"combined bounds")


if __name__ == "__main__":
    main()
