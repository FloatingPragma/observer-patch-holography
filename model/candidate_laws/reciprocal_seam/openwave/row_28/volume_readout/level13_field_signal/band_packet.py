"""Replay the frozen Level 202 drive on the Level 13 archived and control charts."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...expansion_packet.packet_return import DRIVE
from .flight import setup, shortest_paths
from .named_signal import prepare, require, sides, wind


HERE = Path(__file__).resolve().parent
STEPS, LATE, NATIVE = 192, 24, 60


def wave(k, drive):
    """Exact signed circulation after each registered drive and before each free step."""
    p = [3 * row[0] for row in k]
    last = [0] * len(k)
    curr = [drive[0] * v for v in p]
    scale = 1
    d = (drive + [0] * STEPS)[:STEPS+1]
    terms = [tuple((i, v) for i, v in enumerate(row) if v) for row in k]
    for n in range(STEPS):
        yield curr, scale
        delta = (d[n+1]-d[n]) * 9 * scale
        nxt = [18*x - sum(m*curr[j] for j, m in terms[i]) - 81*y + delta*vp
               for i, (x, y, vp) in enumerate(zip(curr,last,p,strict=True))]
        last, curr, scale = curr, nxt, 9 * scale


def native_check(faces, edges, drive, trace):
    blank, stocks, _ = prepare(faces, edges, 0)
    with_drive = deepcopy(blank)
    initial = blank.divergence()
    operated = 0
    for n, (words, scale) in enumerate(trace[:NATIVE]):
        for _ in range(abs(drive[n])):
            wind(with_drive, stocks, faces[0], 1 if drive[n] > 0 else -1)
            operated += 1
        read = [sum(with_drive.read(a,b)-blank.read(a,b) for a,b in sides(face))
                for face in faces]
        require(read == [Q(x,scale) for x in words], "Independent native pulse acquisition differs")
        if n % 5 == 0:
            require(with_drive.divergence() == blank.divergence() == initial, "Changed charge in pulse acquisition")
        with_drive.step()
        blank.step()
    require(operated > 0, "Native prefix did not include any active driving")
    return operated


def count_below_band_edge(k):
    # Exact congruence elimination of K-I. Each nonzero pivot
    # contributes one square. This also excludes eigenvalue one.
    a = [[Q(x - (i == j)) for j,x in enumerate(row)] for i,row in enumerate(k)]
    negative = 0
    for i in range(len(a)):
        q = a[i][i]
        require(q != 0,"Need a pivoted inertia computation at the band edge")
        negative += int(q < 0)
        for j in range(i+1,len(a)):
            for l in range(j,len(a)):
                a[j][l] -= a[j][i]*a[l][i]/q
                a[l][j] = a[j][l]
    return negative


def spectral(k, drive):
    values, modes = np.linalg.eigh(k)
    require(0 < values[0] <= values[-1] < 36, "Not a stable free face chart")
    low = count_below_band_edge(k)
    require(low == sum(values <= 1), "Independent mode count differs from exact inertia")
    omega = 2*np.arcsin(np.sqrt(values)/6)
    spectrum = np.exp(-1j*np.outer(omega, np.arange(len(drive)))) @ np.asarray(drive)
    weights = abs(values * modes[0,:] * spectrum / np.sin(omega))**2
    # K v supplies the magnetic mode amplitudes; the constant factor cancels.
    return {"minimum_face_eigenvalue_numeric": round(float(values[0]),9),
            "modes_strictly_below_one_exact": low, "modes_equal_one_exact":0,
            "free_magnetic_squared_modal_amplitude_fraction_in_band_numeric":
                round(float(sum(weights[values<=1]) / sum(weights)),9)}


def trace_on(k, j, drive):
    return [Q(row[j], scale) for row,scale in wave(k,drive)]


def one_held_comparison(near, far):
    # Calibrate only on source-face-adjacent receiver, then predict equal
    # incremental phase/shape delay. Reject a translation even with a free
    # positive or negative gain if *any* nonzero aligned sample misses.
    i = next(i for i,v in enumerate(near) if v)
    j = next(i for i,v in enumerate(far) if v)
    require(0 <= i < j and all(not w for w in far[:j]), "Unresolved held arrival at distinct records")
    scale = far[j]/near[i]
    mismatch = next(m for m in range(STEPS-j) if scale*near[i+m] != far[j+m])
    return {"near_first_nonzero":i, "held_first_nonzero":j,
            "forced_integer_shift": j-i, "forced_scale_from_first_nonzero":str(scale),
            "first_disagreement_after_onset":mismatch,
            "normalized_delayed_near_forecast":str(near[i+mismatch]/near[i]),
            "normalized_far_read":str(far[j+mismatch]/far[j])}


def report_chart(chart, drive):
    faces,edges,k = setup(chart)
    paths = shortest_paths(k,0)
    path = max(paths.values(), key=lambda route: (len(route), -route[-1]))
    near,far = path[1],path[-1]
    original = list(wave(k,drive))
    count = native_check(faces, edges, drive, original)
    a,b,z = (trace_on(k,j,drive) for j in (near,far,0))
    target_late = trace_on(k,far,[0]*LATE+drive)
    require(target_late == [0]*LATE+b[:-LATE], "Held launch is not the same waveform shifted")
    require(trace_on(k,far,[-s for s in drive]) == [-v for v in b], "Polarity was not recovered")
    require(any(z), "No source preparation")
    cmp = one_held_comparison(a,b)
    return {"chart_faces":len(faces),"native_updates_checked":NATIVE,
            "signed_full_stock_laps_crosschecked":count,
            "held_route_face_indices":path, "held_front_and_shape_check":cmp,
            "held_launch_relative_samples_exactly_repeated":STEPS-LATE,
            "held_signed_wave_sha256":sha256("\n".join(map(str,b)).encode()).hexdigest(),
            **spectral(k, drive)}


def report():
    path = HERE/"aperture.json"
    raw = path.read_bytes()
    j = json.loads(raw)
    out = {"scope":"Same frozen integer narrow-band drive as the Level 202 passive packet. Booked field updates, not physical time.",
            "manifest_sha256":j["source"]["level13_manifest_sha256"],
            "aperture_sha256":sha256(raw).hexdigest(), "frozen_input":DRIVE,
            "held_relative_launch_offset":LATE,
            "archived": report_chart(j, DRIVE), "commissioned_31_faces":report_chart(j["rebooked_control"],DRIVE)}
    require(out["archived"]["modes_strictly_below_one_exact"] == 0
            and out["commissioned_31_faces"]["modes_strictly_below_one_exact"] == 1,
            "The charts no longer distinguish no low mode from a single standing mode")
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify",action="store_true")
    output = json.dumps(report(),indent=2)+"\n"
    if p.parse_args().verify:
        require(output == (HERE/"band-packet.json").read_text(),"Different band packet receipt")
        print("Verified frozen low-band packet on both Level 13 charts")
    else:
        print(output,end="")
