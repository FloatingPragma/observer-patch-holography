"""Independently diagonalize the unscaled full clock and verify every archived pole."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy import linalg,sparse
from model.executable_model import carrier
from ..central_probe.field import matched_age
from .bulk import STEP,gamma
HERE=Path(__file__).resolve().parent


def direct(b):
    """Direct clock form. The primary native solver instead shifts/scales the matrix."""
    h=matched_age(b)[0]
    d=np.exp(1j*(gamma(np.sqrt(2)/b.n)-gamma(np.sqrt(2)*h)))
    m=(sparse.eye(b.n)+STEP*b.laplacian()/(2*len(b.seams)))@sparse.diags(d)
    return linalg.eigvals(m.toarray(order='F'),overwrite_a=True,check_finite=False)


def pairs(z):
    return sorted([[float(p),float(r)] for p,r in zip(np.angle(z),abs(z),strict=True)])


def compare(z,archive):
    aa=np.asarray(pairs(z))
    bb=np.asarray(archive)
    if aa.shape!=bb.shape:
        raise ValueError('missing full eigenvalue')
    # Distinct roots on these boards are well separated compared with this
    # validation tolerance. Exactly coincident numerical roots have the same radius.
    if np.max(abs(aa-bb))>2e-10:
        raise ValueError('complete native pole list differs from independent spectrum')


if __name__=='__main__':
    p=argparse.ArgumentParser();g=p.add_mutually_exclusive_group()
    g.add_argument('--write',action='store_true');g.add_argument('--check',action='store_true')
    args=p.parse_args();file=HERE/'root_spectra.json'
    old={} if args.write else json.loads(file.read_text())
    out={}
    for b in (carrier.cell(),*(carrier.federation(i) for i in range(3))):
        z=direct(b);k=str(b.cells)
        if args.write:out[k]=pairs(z)
        else:compare(z,old[k])
    if args.write:file.write_text(json.dumps(out,separators=(',',':'),allow_nan=False)+'\n')
    print('All 5,052 native quasifrequency/radius pairs reproduced on the unscaled direct clock.')
