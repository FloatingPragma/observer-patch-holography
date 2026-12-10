"""Compare released sharp birth records with the Collider cap-field reader."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import solve

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
RELEASE = "20261203-electric-seams-v1"
KAPPA_THIRDS = 18  # action unit of the Collider strict-pair instrument
MANIFESTS = {1: "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3",
             2: "1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594"}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_run(archive, level):
    raw = (archive / f"level{level}/manifest.json").read_bytes()
    assert digest(raw) == MANIFESTS[level]
    manifest = json.loads(raw)
    assert manifest["release"] == RELEASE
    file = LAW / "runs" / f"level{level}-seed2026120113.npz"
    assert digest(file.read_bytes()) == manifest["files"][manifest["journal"]]["sha256"]
    with np.load(file, allow_pickle=False) as data:
        rows, peers, back, readings = (data[key] for key in ("primary_rows", "neighbors", "reverse", "electric"))
    assert digest(rows.tobytes()) == manifest["files"][f"level{level}/material/rows.u8"]["sha256"]
    assert digest(readings.tobytes()) == manifest["electric_sha256"]
    status = rows[:, 4:7] >> 4
    events = []
    for a, slot in zip(*np.where(status == 1)):
        b = int(peers[a, slot])
        if a >= b:
            continue
        rev = int(back[a, slot])
        f = int(readings[a, slot])
        assert peers[b, rev] == a and status[b, rev] == 1 and int(readings[b, rev]) == -f
        assert rows[a, 1] == rows[b, 1] == 1
        assert sorted([int(rows[a, 0]), int(rows[b, 0])]) == [0, 2]
        assert sorted([int(readings[a, 6]), int(readings[b, 6])]) == [-3, 0]
        assert int(readings[a, 6]) - int(readings[a, 5]) == f
        assert int(readings[b, 6]) - int(readings[b, 5]) == -f
        events.append({"owners": [int(a), b], "slot": int(slot), "outward_thirds": f,
                       "charged_receiver": int(a) if readings[a, 6] == -3 else b})
    wiring = dict(owners=len(rows), level=level, seed=manifest["seed"], peers=peers, back=back,
                  enrolled=(status != 3))
    return wiring, events


def cap_comparison(wiring, event):
    # Orientation follows the Collider chart builder: every seam runs from the lower owner.
    from caps import Cap
    from chart import build
    from screen import screen_model

    chart = build(wiring)
    assert chart.checks()["ok"]
    owners, slots = chart.seam_owner, chart.seam_slot
    peers = wiring["peers"][owners, slots]
    a, b = event["owners"]
    seam = int(np.flatnonzero((owners == a) & (peers == b)).item())
    C = chart.C.toarray()
    D = np.zeros((wiring["owners"], chart.S), dtype=int)
    D[owners, np.arange(chart.S)] = 1
    D[peers, np.arange(chart.S)] = -1
    assert not np.any(D @ C.astype(int))

    # e units; measured work-seam increment, with the other disjoint writes subtracted.
    E = np.zeros(chart.S)
    E[seam] = event["outward_thirds"] / 3
    # q is determined up to a constant. Ground face 0 for this solve. The cap reads differences.
    grounded = C[:, 1:]
    q = np.r_[0, solve(grounded.T @ grounded, grounded.T @ E, assume_a="pos")]
    radiation = C @ q
    static = E - radiation
    curl_error = np.max(np.abs(C.T @ static))
    assert curl_error < 1e-12 and np.max(np.abs(D @ radiation)) < 1e-12
    # Independent projection from the other side of the complex. Only owners in the chart enter.
    active = np.unique(np.r_[owners, peers])[1:]
    dirs = D[active]
    phi = solve(dirs @ dirs.T, dirs @ E, assume_a="pos")
    assert np.max(np.abs(dirs.T @ phi - static)) < 1e-12
    assert np.linalg.norm(static) > 0 and np.linalg.norm(radiation) > 0

    model = screen_model(chart)
    # In this canonical pair the cap's central flux is the raw magnetic flux (zero at the write).
    model.vac = model.vac.with_centring("potential")
    centre_face = int(np.flatnonzero(C[seam])[0])
    caps = []
    for half_angle in (np.pi/4, np.pi/3):
        cap = Cap(model, model.dirs[centre_face], half_angle)
        assert 1 < len(cap.faces) < chart.F / 2 and cap.pure_modes == 0
        red = cap.reduce()
        # q is in e. In the pair instrument one e is three thirds and kappa is 18.
        face_values = 3 * q[cap.faces] / np.sqrt(KAPPA_THIRDS)
        result = red.kick_q(face_values)
        # Grounding a different face alters only the unread common offset.
        shifted = red.kick_q(face_values - 3 * q[-1] / np.sqrt(KAPPA_THIRDS))
        np.testing.assert_allclose(shifted["S"], result["S"], rtol=1e-11)
        assert result["S"] > 1e-6 and result["unresolved_share"] < 1e-4
        caps.append({"half_angle_rad": round(float(half_angle), 9), "faces": cap.faces.tolist(),
                     "area_share": round(float(cap.share), 9),
                     "relative_entropy_nats_birth_or_circulation_only": round(float(result["S"]), 9),
                     "relative_entropy_nats_static_only": 0, "relative_entropy_nats_withheld": 0,
                     "unresolved_share": round(float(result["unresolved_share"]), 9)})

    # Held detector: a facing listener reads the first signed magnetic change from the write.
    # Compute first from the native seam, then independently from the matching circulation.
    native_read = -(C.T @ E) / 3
    comparison = -(C.T @ radiation) / 3
    np.testing.assert_allclose(native_read, comparison, atol=1e-12)
    # Fresh coherent strict-pair replica. A phase and a quarter-turned replica infer the
    # sector phase; the independent owner-cut prediction comes from the Coulomb projection.
    # Units of the pair instrument are thirds and the supplied action is kappa = 18.
    native_curl = C.T @ (3 * E)
    vac = model.vac
    h = vac.h
    c = vac.U.T @ (native_curl / np.sqrt(chart.area))
    omega = np.sqrt(vac.weff)
    weights = c*c / (2 * vac.w * omega * KAPPA_THIRDS)
    angles = 2 * np.arcsin(h * np.sqrt(vac.w) / 2)
    visibility = np.exp(-np.sum(weights * (1 - np.cos(angles))))
    radiated_phase = float(weights @ np.sin(angles))
    sector_phase = h * (3 * static) @ (3 * static) / (2 * KAPPA_THIRDS)
    # Local first-step formula from the electric factor, independent of either projection.
    total_phase = h * (3 * E) @ (3 * E) / (2 * KAPPA_THIRDS)
    np.testing.assert_allclose(total_phase, sector_phase + radiated_phase)
    def quadratures(phase):
        return np.array([1 + visibility * np.cos(phase), 1 + visibility * np.sin(phase)]) / 2
    full, changed = quadratures(total_phase), quadratures(radiated_phase)
    measured_phase = np.arctan2(2 * full[1] - 1, 2 * full[0] - 1)
    # The face-derived radiative first-step phase uses only its independent electric energy.
    face_phase = h * (3 * radiation) @ (3 * radiation) / (2 * KAPPA_THIRDS)
    inferred_static = (KAPPA_THIRDS / (9 * h)) * (measured_phase - face_phase)
    np.testing.assert_allclose(inferred_static, static @ static / 2)
    pair = {"fresh_coherent_replicas": True, "first_appointment_field_steps": 1,
            "visibility": round(float(visibility), 9),
            "full_electric_factor_cosine_and_sine_probabilities": np.round(full, 9).tolist(),
            "radiation_only_factor_cosine_and_sine_probabilities": np.round(changed, 9).tolist(),
            "whole_phase_rad": round(float(measured_phase), 9),
            "radiative_phase_rad": round(float(face_phase), 9),
            "quadrature_inferred_static_electric_energy_e_squared": round(float(inferred_static), 9)}
    return {"pair_echo": pair, "source": event, "owners_in_chart": chart.V, "enrolled_seams": chart.S, "faces": chart.F,
            "cap_centre_face": centre_face, "cap_readings": caps,
            "owner_gauss_change_e_native_and_static": [float(x) for x in (D @ E)[[a, b]]],
            "owner_gauss_change_e_circulation_only": [0, 0],
            "first_magnetic_receipts": {str(f): float(native_read[f]) for f in np.flatnonzero(native_read)},
            "initial_quadratic_electric_energy_e_squared": {
                name: round(float(read @ read / 2), 9)
                for name, read in [("total", E), ("static", static), ("circulating", radiation)]}}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="electric release observations directory")
    parser.add_argument("--collider", type=Path, default=LAW.parents[3] / "large-defect-collider")
    parser.add_argument("--check", action="store_true", help="compare with the committed receipt")
    args = parser.parse_args()
    library = args.collider / "science/sphere_vacuum"
    sys.path.insert(0, str(library))
    out = {"release": RELEASE, "seed": 2026120113, "declared_action_unit_in_thirds": KAPPA_THIRDS, "manifest_sha256": MANIFESTS,
           "collider_reader_sha256": {p: digest((library / p).read_bytes())
                                     for p in ("chart.py", "screen.py", "vacuum.py", "caps.py")}, "spheres": {}}
    for level in (1, 2):
        wiring, events = read_run(args.archive, level)
        out["spheres"][level] = {"strict_births": events, "zero_writes": sum(e["outward_thirds"] == 0 for e in events)}
        if level == 2:
            event = next(e for e in events if e["outward_thirds"])
            out["isolated_first_nonzero_write_L2"] = cap_comparison(wiring, event)
    target = HERE / "readings.json"
    serial = json.dumps(out, indent=2) + "\n"
    if args.check:
        if serial != target.read_text():
            raise ValueError("Receipt differs")
    else:
        target.write_text(serial)


if __name__ == "__main__":
    main()
