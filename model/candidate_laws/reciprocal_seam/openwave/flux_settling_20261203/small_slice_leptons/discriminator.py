"""Compare the diagonal electrode readouts on an actual three-mark face against two positive circulants."""
import argparse
import json
from pathlib import Path
from contextlib import closing

from measure import digest, open_db, require

import numpy as np


def compare(report, catalogue):
    omega = np.exp(2j*np.pi/3)
    fourier = np.asarray([[omega**(j*k)/np.sqrt(3) for k in range(3)] for j in range(3)])
    rotation = np.roll(np.eye(3),1,axis=0)
    rates = []
    for name, coefficient in (("real_balanced",1/np.sqrt(2)),("complex_balanced",(7+1j)/10)):
        response=np.eye(3)+coefficient*rotation+np.conj(coefficient)*rotation.T
        values = np.real(np.diag(fourier.conj().T @ response @ fourier))
        np.testing.assert_allclose(response@fourier,fourier*values,rtol=0,atol=1e-14)
        np.testing.assert_allclose(np.diag(response),1,rtol=0,atol=1e-14)
        np.testing.assert_allclose(np.diag(response@response),2,rtol=0,atol=1e-14)
        assert np.min(values)>0
        np.testing.assert_allclose((values@values)/(values.sum()**2),2/3,rtol=0,atol=1e-14)
        rates.append(dict(response=name,roots=values.tolist(),squared_rates=(values**2).tolist(),
                          distinct_rates=len(set(np.round(values**2,12))),koide=2/3))
    def loc_readoff(values):
        # For any three separately read electrode values, each Fourier character has the same sharp histogram.
        weights = (fourier.conj()*fourier).real
        np.testing.assert_allclose(weights,np.full((3,3),1/3),rtol=0,atol=1e-14)
        return [{str(v):values.count(v)/3 for v in sorted(set(values))} for k in range(3)]
    witness=report["faces"]["examples"]["lower_z"]
    tags=witness["three_terminal_records"]
    catfile=catalogue/"catalogue.json"
    require(digest(catfile)==report["catalogue_sha256"],"Study names a different catalogue")
    manifest=json.loads(catfile.read_bytes())
    offset=int(witness["third_receipts"][0]["source"])-int(report["address_base"])
    with closing(open_db(catalogue,manifest["routes"]["l202"])) as db:
        linked=[v for (v,) in db.execute("SELECT component_id FROM stations WHERE station=?",(offset,))]
    components=[]
    for ident in linked:
        part=next(v for v in manifest["parts"] if v["first"]<=ident<=v["last"])
        with closing(open_db(catalogue,part)) as db:
            if db.execute("SELECT 1 FROM faces WHERE component_id=? AND face_id=?",(ident,witness["face_id"])).fetchone():
                components.append(ident)
    require(len(components)==1,"Source and marked face do not identify a unique footprint")
    return dict(run=report["run"],catalogue_sha256=report["catalogue_sha256"],component_id=components[0],face_id=witness["face_id"],start_address=witness["start_address"],
                oriented_strict_seams=witness["strict_oriented_edges"],actual_primary_flux_thirds=[x["primary_flux_thirds"] for x in witness["signed_strict_readings"]],actual_booked_terminal_records=tags,
                corroborating_third_observer=witness["third_receipts"],hypothetical_circulant_controls=rates,
                predicted_distribution_of_these_three_electrode_labels_by_fourier_character=loc_readoff(tags),
                predicted_distribution_of_primary_flux_labels_by_fourier_character=loc_readoff([x["primary_flux_thirds"] for x in witness["signed_strict_readings"]]),
                scope="A sharp comparison of the three separately enrolled electrode labels is diagonal. The quoted predictions concern a hypothetical unit-norm face character read by that sharp position instrument. The full native data give separate Book and terminal receipts. No three-position coherent preparation, one-third-turn eigenphase or rest-energy rate was enrolled on this face.")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("censuses",type=Path,nargs="+");p.add_argument("--out",type=Path,required=True)
    p.add_argument("--catalogues",type=Path,nargs="+",required=True)
    a=p.parse_args()
    if len(a.censuses)!=len(a.catalogues):p.error("Supply one catalogue per census in the same order")
    a.out.write_text(json.dumps([compare(json.loads(x.read_bytes()),c) for x,c in zip(a.censuses,a.catalogues)],indent=2)+"\n")
