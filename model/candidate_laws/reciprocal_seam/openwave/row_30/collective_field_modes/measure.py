"""Every-face exact observability and a held free-wave reading on two registered spheres."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
P = 1009
H = 1/3
DIGEST = {1:"af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
          2:"1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"}


def rank_mod(mat):
    mat = mat.copy() % P
    rank = 0
    for col in range(mat.shape[1]):
        nz = np.flatnonzero(mat[rank:,col])
        if not len(nz):
            continue
        pivot = rank + int(nz[0])
        mat[[rank,pivot]] = mat[[pivot,rank]]
        factors = (mat[rank+1:,col] * pow(int(mat[rank,col]), -1, P)) % P
        mat[rank+1:] = (mat[rank+1:] - factors[:,None]*mat[rank]) % P
        rank += 1
        if rank == len(mat):
            break
    return rank


def read(archive, level):
    from chart import build
    manifest = (archive / f"level{level}/manifest.json").read_bytes()
    assert hashlib.sha256(manifest).hexdigest() == DIGEST[level]
    run = json.loads(manifest)
    npz = LAW / "runs" / f"level{level}-seed2026120113.npz"
    assert hashlib.sha256(npz.read_bytes()).hexdigest() == run["files"][run["journal"]]["sha256"]
    with np.load(npz) as z:
        status = z["primary_rows"][:,4:7] >> 4
        peers, back = z["neighbors"], z["reverse"]
        chart = build(dict(owners=len(status), level=level, peers=peers, back=back, enrolled=status!=3))
    C = chart.C.astype(int)
    S = (C.T @ C).toarray()
    corners = np.rint(6*chart.area).astype(int)
    np.testing.assert_allclose(corners, 6*chart.area, atol=1e-10)
    inv_area = [6*pow(int(a), -1, P) % P for a in corners]
    M = np.array(inv_area)[:,None] * S % P
    n = chart.F
    powers = [np.eye(n,dtype=np.int64)]
    for k in range(1,n):
        powers.append(powers[-1] @ M % P)
    powers = np.stack(powers)
    ranks = [rank_mod(powers[:,f,:]) for f in range(n)]
    assert ranks == [n] * n

    eig, U = eigh(S / np.sqrt(np.outer(chart.area, chart.area)))
    assert abs(eig[0]) < 1e-12 and np.all(eig[1:] > 0) and H*H*eig[-1] < 4
    theta = 2*np.arcsin(H*np.sqrt(np.maximum(eig, 0))/2)
    theta[0] = 0
    # Identify the mode that puts most of its magnetic quadratic norm on any one face.
    mass = np.sort(U[:,1:]**2,axis=0)[::-1].cumsum(axis=0)
    source,j = np.unravel_index(np.argmax(U[:,1:]**2), (n,n-1))
    j += 1
    listener = int(np.argsort(-U[:,j]**2)[1])
    def owners(f):
        slots = np.flatnonzero(C[:,f].toarray().ravel())
        return sorted({int(i) for s in slots for i in (chart.seam_owner[s],
                      peers[chart.seam_owner[s],chart.seam_slot[s]])})
    length = 2048
    basis = np.cos((np.arange(length)[:,None] - 0.5)*theta)/np.cos(theta/2)
    cond = np.linalg.cond(basis)
    assert cond < 1e6
    # A single local magnetic pulse at appointment zero. No rebooking or further driving.
    # Each owner participating in a face can read its oriented circulation and face flux.
    E = np.zeros((chart.S,2))
    B = np.zeros((n,2))
    B[source,0] = 1
    seq = []
    for tick in range(length):
        seq.append([B[source,0],B[listener,0],B[listener,1]])
        B -= H*(C.T@E)/chart.area[:,None]
        E += H*(C@B)
    seq = np.array(seq)
    assert not np.any(seq[:,2])
    source_fit = np.linalg.lstsq(basis,seq[:,0],rcond=None)[0]
    local_weight = source_fit[j]
    forecast = local_weight * U[listener,j] / U[source,j] * np.sqrt(chart.area[source]/chart.area[listener])
    listener_fit = np.linalg.lstsq(basis,seq[:,1],rcond=None)[0]
    held = listener_fit[j]
    assert np.max(np.abs(seq[:,0] - basis @ source_fit)) < 1e-9
    assert np.max(np.abs(seq[:,1] - basis @ listener_fit)) < 1e-9
    assert abs(held-forecast)<1e-10 and abs(local_weight - U[source,j]**2)<1e-10
    gap = min(abs(theta[k]-theta[j]) for k in range(n) if k!=j)
    return {"manifest_sha256":DIGEST[level],"owners_in_chart":chart.V,"faces":n,"enrolled_seams":chart.S,
            "observability_prime":P,"min_rank_over_all_faces":min(ranks),"max_rank":max(ranks),
            "number_of_faces_with_full_rank":ranks.count(n),
            "largest_three_face_magnetic_norm_fraction_across_harmonics":round(float(mass[2].max()),9),
            "fewest_faces_covering_90_percent_of_any_harmonic_magnetic_norm":int(np.where(mass.max(axis=1)>=0.9)[0][0])+1,
            "strongest_one_face_mode":{
                "source_face":int(source), "source_owners":owners(source), "listener_face":listener,
                "listener_owners":owners(listener),"nonconstant_mode_index_one_based":int(j),
                "phase_rad_per_declared_field_step":round(float(theta[j]),9),
                "nearest_separation_rad_per_step":round(float(gap),9),
                "source_magnetic_norm_fraction":round(float(local_weight),9),
                "listener_magnetic_norm_fraction":round(float(U[listener,j]**2),9),
                "magnetic_readings_per_face":length, "modal_fit_condition":round(float(cond),5),
                "listener_signed_line_predicted":round(float(forecast),9),
                "listener_signed_line_measured_from_free_trace":round(float(held),9),
                "withheld_pulse_signed_line_at_listener":0}}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("archive",type=Path)
    args.add_argument("--collider",type=Path,default=LAW.parents[3]/"large-defect-collider")
    args.add_argument("--check",action="store_true")
    opt = args.parse_args()
    chart = opt.collider/"science/sphere_vacuum/chart.py"
    sys.path.insert(0,str(chart.parent))
    out = {"release":"20261203-electric-seams-v1","collider_chart_sha256":hashlib.sha256(chart.read_bytes()).hexdigest(),
           "levels":{str(l):read(opt.archive,l) for l in (1,2)}}
    serial = json.dumps(out,indent=2)+"\n"
    target = HERE/"readings.json"
    if opt.check:
        if target.read_text()!=serial:
            raise ValueError("Receipt changed")
    else:
        target.write_text(serial)


if __name__ == "__main__":
    main()
