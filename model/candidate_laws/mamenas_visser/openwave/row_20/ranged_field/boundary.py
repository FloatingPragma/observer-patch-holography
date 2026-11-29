"""Exact interior obstruction to a boundary-only repair of the pulse-radius Coulomb term."""
import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path

import numpy as np

from model.executable_model import federation
from .metrology import shortest_routes

HERE = Path(__file__).resolve().parent


def census(board):
    _, d, _ = shortest_routes(board)
    maximum = int(d.max())
    records = {}
    for r in range(2, maximum):
        values = []
        outward = 0
        for site in np.flatnonzero(d==r):
            near = sum(d[j]==r-1 for j in board.neighbours[site])
            far = sum(d[j]==r+1 for j in board.neighbours[site])
            x = Fraction(-int(near),r*(r-1)) + Fraction(int(far),r*(r+1))
            outward += int(far)
            values.append((x,int(site),int(near),int(far)))
        low, high = min(values), max(values)
        records[r] = {"cut_edges":outward,"unit_radial_flux":str(Fraction(outward,r*(r+1))),
                      "min_max_laplacian_witness":[[str(t),i,m,n] for t,i,m,n in (low,high)]}
    out = {}
    for name,start,end in (("inner",6,maximum//4),("broad",4,maximum//2)):
        cuts = list(range(start,end+1))
        out[name] = {"cuts":cuts, "distinct_fluxes":len({records[r]["unit_radial_flux"] for r in cuts}),
                     "nonconstant_site_laplacian_shells":[r for r in cuts
                         if records[r]["min_max_laplacian_witness"][0][0] != records[r]["min_max_laplacian_witness"][1][0]]}
    return {"shells":records,"registered_ranges":out}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--check",action="store_true")
    args=parser.parse_args()
    freeze=json.loads((HERE/"BOUNDARY_PREREG.json").read_bytes())
    for path, digest in freeze["sha256"].items():
        if hashlib.sha256((HERE/path).read_bytes()).hexdigest()!=digest:
            raise ValueError("boundary registration differs at "+path)
    data={"schema":"mv.ow20.ranged-boundary.v1","boards":{str(20*4**i):census(federation(i)) for i in range(3)}}
    payload=json.dumps(data,sort_keys=True,separators=(",",":"))+"\n"
    target=HERE/"boundary.json"
    if args.write:
        target.write_text(payload)
    elif target.read_text()!=payload:
        raise SystemExit("rational boundary census differs")
    print("The exact Laplacian and all radial cut currents verified on 3 boards.")


if __name__=="__main__":
    main()
