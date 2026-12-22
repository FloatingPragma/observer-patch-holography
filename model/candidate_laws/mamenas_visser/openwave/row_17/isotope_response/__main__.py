"""Rebuild the frozen model-observer counts or run the changed ordinary service."""
import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law

from .all_sites import exhaustive, verify_witnesses
from .composites import beta_daughter,catalogue_witness,face_acquisition
from .instrument import (Apparatus, EDGES, POST_SHOTS, READ_SHOTS, STATIONS, num,
                         rng, stock)
from .survey import full_cell,primary

HERE=Path(__file__).resolve().parent


def service_audit(apparatus):
    residual=0.
    leakage=0.
    for edge in EDGES:
        for x,y in ((0.,1.),(.5,.5),(1.,1/3),(0.,.5),(1/3,1/3)):
            for station in ("exact",*STATIONS):
                s=apparatus.posting(station,"cell",0,edge,x,y)
                u=law.seam_unitary(law.cell_seam_terms(edge),s,commutator=apparatus.commutator)
                operators=law.kraus(u)
                for rho in (stock(x),stock(y)):
                    residual=max(residual,float(np.max(abs(law.channel(operators,rho)-rho))))
                for label in (0,1):
                    defect=law.SECTORS[1-label] @ u @ law.SECTORS[label]
                    leakage=max(leakage,float(np.max(abs(defect))))
    census={}
    for station in STATIONS:
        sampler=rng("independent charge and daughter",station)
        count={}
        for x in (0.,.5,1.):
            second=int(sampler.binomial(READ_SHOTS,np.trace(law.SECTORS[1] @ stock(x)).real))
            count[str(x)]=[READ_SHOTS-second,second]
        census[station]={"first_second":count,"six_catalogue_faces":beta_daughter(apparatus,station)}
    return {"maximum_stationary_matrix_entry_error":float(f"{residual:.4g}"),
            "opposite_sector_block_norm_max":leakage,"independent_census":census}


def certify(pair):
    for label in ("01","10"):
        exact=pair[label]["exact"]["connected_by_matched_blank_word"]
        if not (0.03412<exact["01"]<0.03414 and exact["00"]<0<exact["11"]):
            raise ValueError("native balanced unlike-stock curvature is absent")
        for station in STATIONS:
            p=pair[label][station]["connected_by_matched_blank_word"]
            if min(p[k] for k in ("01","10"))<.033:
                raise ValueError("measured public booking erased the balanced shift")
    for label in ("00","11"):
        if max(pair[label]["exact"]["connected_by_matched_blank_word"].values())>=0:
            raise ValueError("like-stock comparison changed sign")


def build():
    a=Apparatus()
    pair=primary(a)
    certify(pair)
    cells=full_cell(a)
    unrestricted=exhaustive()
    visible=verify_witnesses(a,unrestricted)
    faces=face_acquisition(a)
    witness=catalogue_witness(a)
    audit=service_audit(a)
    changed=Apparatus(False)
    null=primary(changed)
    return {"posting_trials_per_AA_BB_AB":POST_SHOTS,"trials_per_Ramsey_axis":READ_SHOTS,
            "pair":pair,"pair_without_commutator":null,"compact_full_cell":cells,
            "all_site_full_cell":unrestricted,"all_site_witness_banks":visible,
            "composite":faces,"determinant_and_charge_witness":witness,
            "stationarity_and_sector":audit,"posting_negative_counts_AA_BB_AB":dict(sorted(a.banks.items()))}


def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument("--write",action="store_true")
    parser.add_argument("--mutate",action="store_true")
    args=parser.parse_args()
    if args.mutate:
        try:
            certify(primary(Apparatus(False)))
        except ValueError as e:
            print(f"Changed native service rejected: {e}.")
            raise SystemExit(1) from None
        raise SystemExit("changed law unexpectedly passed")
    text=json.dumps(build(),sort_keys=True,separators=(",",":"),allow_nan=False)+"\n"
    path=HERE/"RESULTS.json"
    if args.write:
        path.write_text(text)
    elif path.read_text()!=text:
        raise SystemExit("The measured source disagrees with RESULTS.json.")
    print("Rebuilt all native stationary bookings, stock and composite phase and charge counts.")


if __name__=="__main__":
    main()
