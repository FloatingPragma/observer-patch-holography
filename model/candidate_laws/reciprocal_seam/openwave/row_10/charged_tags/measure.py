"""Charged work readouts on either side of a neutral passage, with retained refusals."""

import argparse
from itertools import permutations, product
import json
from math import acos, asin, atan2, degrees, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from .columns import COLLIDER, HERE, PREREG, check_mount, digest, require, take_columns

EPS = PREREG["gates"]["precision"]
EYE = np.eye(3)
CLOCK = PREREG["clock"]


def same(a, b, label):
    require(np.max(np.abs(np.asarray(a) - b)) < EPS, label)


def contrasts(n):
    # Two occupied/vacant contrasts on the full rim, including at an endpoint.
    return np.eye(n) * 2 * PREREG["opening"]["contrast"]


def swaps(space):
    n = len(space["words"])
    result = []
    for col in space["columns"]:
        targets = col["targets"]
        require(sorted(targets) == list(range(n)), "missing arm")
        m = np.eye(n)[:, targets]
        same(m, m.T, "inverse")
        same(np.trace(m), n-2, "exchanged pair")
        result.append(m)
    return result


def hamiltonian(space, exchange=1, electric=1, middle=True):
    n = len(space["words"])
    projectors = [(np.eye(n)-s)/2 for s in swaps(space)]
    require((len(projectors), n) in ((2, 3), (7, 6)), "wrong instrument")
    if n == 6 and not middle:
        projectors.pop()
    work = []
    for w in space["words"]:
        require(sum(v*v for v in w["flux"]) == w["squareSum"], "seam work")
        work.append(w["squareSum"] / (2 * PREREG["opening"]["kappa"]))
    return contrasts(n) + exchange * sum(projectors) + electric * np.diag(work)


def charged(space, exchange=1, electric=1):
    h = hamiltonian(space, exchange, electric)
    energies, basis = np.linalg.eigh(h)
    require(np.min(np.diff(energies)) > EPS, "unresolved work")
    same(basis.T @ basis, EYE, "charged analyser")
    return energies, basis


def vertex(receipts, probe):
    """Each matrix has arm preparation and recombination amplitudes of 1/sqrt(3)."""
    require(len(receipts) == 3 and all(len(r) == 3 for r in receipts), "arm count")
    arms = np.zeros((3, 3, 3))
    for i, records in enumerate(receipts):
        for k, r in enumerate(records):
            require((r["input"], r["arm"]) == (i, k), "wrong preparation")
            if r["probe"] == probe:
                require(r["output"] is not None and r["cut"] == (0 if probe == 5 else -3),
                        "wrong daughter charge")
                arms[k, r["output"], i] += 1/3
            else:
                require(r["probe"] == 0 and r["output"] is None, "wrong rejection")
    ports = np.fft.fft(arms, axis=0)
    same(ports[0], EYE/3, "bright arm")
    for matrix in ports:
        same(matrix.conj().T @ matrix, EYE/9, "arm norm")
    return ports, arms


def calibrate(track):
    """Record preparation, herald and charged vertex probabilities separately."""
    probabilities = []
    for branch in track["records"]:
        require(len(branch) == 2, "both strict services")
        p = 1.
        for term in branch:
            p *= (term["amplitudeHalves"]/2)**2
        probabilities.append(p)
    same(sum(probabilities), 1, "lost herald")
    require(all(r == {"cut": -3, "probe": 0} for r in track["absent"]), "empty receiver")
    require(all(r == {"from": 0, "to": 0, "cut": 0} for r in track["wrongSign"]), "idle charge")
    require(track["quiet"] == [5]*3, "withheld")
    require(track["reverse"] == [{"from": 0, "to": -3, "target": 3+i} for i in range(3)],
            "inverse")
    return vertex(track["send"], 5), vertex(track["receive"], 4)


def observed_clock(t):
    dimer = (np.eye(2) - np.eye(2)[::-1])/2
    ret = abs(expm(-0.5j*t*dimer)[0, 0])**2
    return 2*ret - 1


def passage(space, t, exchange=1, electric=1, middle=True):
    h = hamiltonian(space, exchange, electric, middle)
    u = expm(-1j*t*h)
    same(u.conj().T @ u, np.eye(6), "flight loss")
    return u[3:, :3]


def effect(m):
    # Separate launches on individual sites and the six real and phase pairs.
    def read(v):
        return np.linalg.norm(m @ v)**2
    a = np.array([read(e) for e in EYE])
    e = np.diag(a).astype(complex)
    checks = []
    for i, j in ((0, 1), (0, 2), (1, 2)):
        real, imag = [read((EYE[i]+z*EYE[j])/sqrt(2)) for z in (1, 1j)]
        mean = (a[i]+a[j])/2
        e[i, j] = real-mean - 1j*(imag-mean)
        e[j, i] = e[i, j].conjugate()
        checks.append([real, imag])
    same(e, m.conj().T @ m, "arrival tomography")
    return dict(sites=a, real_and_i=checks, spectrum=np.linalg.eigvalsh(e))


def read(m, source, receiver, apparatus, copy_arm=False):
    """All-start outputs. Matrices are indexed by charged source, then receiver."""
    (launch, arms), (catch, _) = apparatus
    start = source[0] ** 2
    require(min(start) > EPS, "empty source line")
    send = arms if copy_arm else [launch[0]]
    live = [s @ source for s in send]
    delivered = [m @ v for v in live]
    def norm(vecs):
        return sum(np.sum(abs(v)**2, axis=0) for v in vecs)
    ready, there = norm(live), norm(delivered)
    launch_dark = norm([s @ source for s in launch[1:]])
    arrive_dark = norm([s @ v for s in catch[1:] for v in delivered])
    charged_counts = sum(abs(receiver.T @ catch[0] @ v)**2 for v in delivered).T
    exits = dict(source_wrong=1-ready-launch_dark, source_dark=launch_dark,
                 missing=ready-there, receiver_wrong=there-arrive_dark-charged_counts.sum(axis=1),
                 receiver_dark=arrive_dark)
    same(sum(exits.values())+charged_counts.sum(axis=1), np.ones(3), "terminal partition")
    require(min(np.min(p) for p in exits.values()) > -EPS, "negative probabilities")
    joint = start[:, None]*charged_counts
    lost = {name: start*v for name, v in exits.items()}
    same(joint.sum()+sum(a.sum() for a in lost.values()), 1, "normalization")
    # Independent measurement of presence in the second bank before touching its probe.
    arrival = np.sum(abs(m)**2 @ (source**2), axis=0) if copy_arm else norm([m @ source])
    same(there, arrival/9, "arrival by source tag")
    same(joint.sum(axis=1), start*arrival/81, "calibration of combined efficiency")
    conditional = None if min(arrival) <= EPS else 81*joint/(start*arrival)[:, None]
    return dict(launch=start, arrival=arrival, joint=joint, exits=lost, conditional=conditional)


def features(x):
    return np.array([1-x, 2*(1-x*x), 1-4*x**3+3*x])


def survive(x, products):
    return 1-2*products @ features(x)


def predict(x, products):
    """Reciprocity and the row sums determine the other six readings."""
    s = survive(x, products)
    return np.array([[s[i] if i == j else (1-s[i]-s[j]+s[3-i-j])/2
                      for j in range(3)] for i in range(3)])


def infer(clocks, survival):
    # Only the three same-tag fractions at each of the first three delays enter.
    design = np.array([features(x) for x in clocks])
    require(abs(np.linalg.det(design)) > EPS, "aliased delays")
    products = np.linalg.solve(design, (1-np.array(survival))/2).T
    require(np.min(products) > EPS, "unresolved mode")
    a, b, c = products.T
    weights = np.sqrt(np.array([a*c/b, a*b/c, b*c/a]).T)
    same(weights.sum(axis=0), 1, "mode sum")
    same(weights.sum(axis=1), 1, "tag sum")
    # Real orthogonal consistency up to signs of rows and columns.
    solutions = []
    for choice in product((-1, 1), repeat=4):
        signed = np.sqrt(weights)
        signed[1:, 1:] *= np.reshape(choice, (2, 2))
        if np.max(abs(signed @ signed.T-EYE)) < EPS:
            solutions.append(signed)
    require(len(solutions) == 1, "no unique real frame up to signs")
    return dict(products=products, weights=weights, oriented=solutions[0],
                determinant=np.linalg.det(design), condition=np.linalg.cond(design))


def coordinates(w):
    return {"12": degrees(atan2(sqrt(w[0, 1]), sqrt(w[0, 0]))),
            "13": degrees(asin(sqrt(w[0, 2]))),
            "23": degrees(atan2(sqrt(w[1, 2]), sqrt(w[2, 2])))}


def compare_angles(w):
    envelope = PREREG["gates"]["pdg_table_14_7_degrees_envelope"]
    trials = []
    for rows, cols in product(permutations(range(3)), repeat=2):
        angles = coordinates(w[np.ix_(rows, cols)])
        exclude = [k for k, (lo, hi) in envelope.items() if not lo <= angles[k] <= hi]
        trials.append(dict(tags=rows, modes=cols, degrees=angles, outside=exclude))
    return dict(ordered=coordinates(w), relabellings=trials,
                compatible=sum(not t["outside"] for t in trials))


def bridge(setting):
    """Matched one-to-one transfers without a propagation wait."""
    adj = swaps(setting["flight"])
    j = adj[2] @ adj[6] @ adj[5]
    same(j[3:, :3], EYE, "direct booking")
    return j[3:, :3]


def clocks():
    return [("survival", 2*acos(x)) for x in CLOCK["survival_only"]] + [
        ("held", 2*acos(x)) for x in CLOCK["reserved"]] + [
        ("repeat", s*pi) for s in CLOCK["extra_times_pi"]]


def challenge(settings, src, rec, apparatus):
    zero, plus, minus = settings
    off = [charged(zero[key], electric=0)[1] for key in ("before", "after")]
    controls = []
    for role, t in clocks():
        x = observed_clock(t)
        m = passage(zero["flight"], t)
        field_off = passage(zero["flight"], t, electric=0)
        def test(m, s=src, r=rec, copy=False):
            d = read(m, s, r, apparatus, copy)
            return dict(arrival=d["arrival"], joint=d["joint"], conditional=d["conditional"])
        current = test(m)
        cases = dict(field_off=test(field_off), field_off_fresh=test(field_off, *off),
                     half_exchange=test(passage(zero["flight"], t, exchange=0.5)),
                     arm_copied=test(m, copy=True), permuted=test(m, r=rec[:, [1, 0, 2]]))
        for name, setting in (("positive", plus), ("negative", minus)):
            alt = passage(setting["flight"], t)
            cases[name] = test(alt)
            cases[name+"_fresh"] = test(alt, *[charged(setting[k])[1] for k in ("before", "after")])
            same(cases[name]["joint"], current["joint"], "winding with fixed readout")
        same(cases["field_off"]["joint"], current["joint"], "field with fixed readout")
        same(cases["permuted"]["joint"], current["joint"][:, [1, 0, 2]], "mislabel")
        if current["conditional"] is not None:
            same(cases["field_off_fresh"]["conditional"], EYE, "unmixed standard")
        controls.append(dict(clock=x, role=role, cases=cases))
    booked = bridge(zero)
    instant = dict(matched=read(booked, src, rec, apparatus),
                   right_only=read(booked, src, charged(plus["after"])[1], apparatus),
                   recorded_arm=read(booked, src, rec, apparatus, True))
    same(instant["matched"]["conditional"], EYE, "no relative phase")
    for key in ("right_only", "recorded_arm"):
        require(np.max(abs(instant[key]["conditional"]-EYE)) > .001, "silent false change")
    check = controls[3]["cases"]
    require(np.max(abs(check["half_exchange"]["joint"]-check["field_off"]["joint"])) > .00001,
            "inert motion control")
    return dict(instant=instant, passages=controls, off_launch=off[0][0]**2,
                winding_launch={str(s["winding"]): charged(s["before"])[1][0]**2
                                for s in (plus, minus)})


def experiment(track):
    aperture = calibrate(track)
    settings = track["settings"]
    zero = settings[0]
    u, a = charged(zero["before"])
    v, b = charged(zero["after"])
    same(a.T @ b @ b.T @ a, EYE, "complete probes")
    same(abs(a.T @ b), EYE, "matched calibration")
    flight = zero["flight"]
    samples, direct = [], []
    for role, t in clocks():
        x = observed_clock(t)
        rim = passage(flight, t, middle=False)
        survey = effect(rim)
        # Keep the absolute returns on a lossy comparison. Do not fit a common rate.
        raw = read(rim, a, b, aperture)
        raw.pop("conditional")
        direct.append(dict(role=role, pi_units=t/pi, clock=x, effect=survey, read=raw))
        uniform = passage(flight, t)
        comparison = effect(uniform)
        same(comparison["spectrum"], 1-x*x, "unbalanced passage")
        outcomes = read(uniform, a, b, aperture)
        samples.append(dict(role=role, pi_units=t/pi, clock=x, effect=comparison, read=outcomes))
    require(np.ptp(direct[0]["effect"]["spectrum"]) > .001, "insensitive input test")
    train = [row for row in samples if row["role"] == "survival"]
    fitted = infer([r["clock"] for r in train],
                   [r["read"]["conditional"].diagonal() for r in train])
    errors = []
    for r in samples:
        pred = predict(r["clock"], fitted["products"])
        expected = r["read"]["launch"][:, None]*(1-r["clock"]**2)*pred/81
        same(r["read"]["joint"], expected, "held all-start frequencies")
        if r["read"]["conditional"] is not None:
            err = np.max(abs(r["read"]["conditional"]-pred))
            require(err < EPS, "held appearance")
            errors.append(err)
        r["forecast_joint"] = expected
    # This cross-check is done after the inversion and uses no fitted angles.
    k = hamiltonian(zero["before"], electric=0)
    eig, q = np.linalg.eigh(k)
    same(eig-eig[0], [0, .5, 1.5], "calibrated neutral gaps")
    same((a.T @ q)**2, fitted["weights"], "independent mode check")
    require(np.max(abs(samples[0]["read"]["conditional"]-samples[3]["read"]["conditional"]))
            > .001, "constant")
    return dict(charged_work=[u, v], neutral_gaps=eig-eig[0], direct=direct,
                equal=samples, inversion=fitted, angles=compare_angles(fitted["weights"]),
                comparisons=len(errors), error_below=EPS, controls=challenge(settings, a, b, aperture))


def rounded(x):
    if isinstance(x, np.ndarray):
        return rounded(x.tolist())
    if isinstance(x, dict):
        return {key: rounded(v) for key, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rounded(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return round(float(x), 12) or 0.
    return x


def check_equal(x, y):
    if isinstance(x, dict):
        require(isinstance(y, dict) and x.keys() == y.keys(), "different objects")
        for k in x:
            check_equal(x[k], y[k])
    elif isinstance(x, list):
        require(isinstance(y, list) and len(x) == len(y), "different arrays")
        for a, b in zip(x, y):
            check_equal(a, b)
    elif isinstance(x, float):
        require(type(y) is float and abs(x-y) < EPS, "different numerical record")
    else:
        require(type(x) is type(y) and x == y, "different outcome")


def report(columns):
    a, b = [rounded(experiment(columns["tracks"][r])) for r in ("level202-r3000", "level1")]
    check_equal(a, b)
    return dict(release=columns["release"], runs=PREREG["tracks"],
                scope="Common readings of the two supplied instruments. No species assignment.",
                units="Exchange action. Matrices have sender rows and receiver columns.",
                **a)


def encode(data):
    # Retain small records on one line, with line breaks between settings.
    def render(x, depth):
        text = json.dumps(x, allow_nan=False, ensure_ascii=False)
        if len(text)+depth*2 <= 114 or not isinstance(x, (list, dict)):
            return text
        pad = "  "*depth
        if isinstance(x, dict):
            start, end = "{", "}"
            values = [json.dumps(k)+": "+render(v, depth+1) for k, v in x.items()]
        else:
            start, end = "[", "]"
            values = [render(v, depth+1) for v in x]
        return start+"\n"+",\n".join(pad+"  "+v for v in values)+"\n"+pad+end
    return render(data, 0)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group(required=True)
    modes.add_argument("--save", action="store_true")
    modes.add_argument("--verify", action="store_true")
    parser.add_argument("--collider", type=Path, default=COLLIDER)
    parser.add_argument("--archive", type=Path)
    args = parser.parse_args()
    if args.archive:
        check_mount(args.archive)
    columns = take_columns(args.collider)
    readings = report(columns)
    if args.save:
        require(not any((HERE/f).exists() for f in ("columns.json", "readings.json")),
                "receipts exist, use --verify")
        (HERE/"columns.json").write_text(encode(columns))
        (HERE/"readings.json").write_text(encode(readings))
    else:
        require(json.loads((HERE/"columns.json").read_text()) == columns, "different native data")
        check_equal(readings, json.loads((HERE/"readings.json").read_text()))
    print("Signed columns", digest(HERE/"columns.json"))
    print("Readings", digest(HERE/"readings.json"))
    print("Work order", readings["angles"]["ordered"])
    print("Permutations inside all intervals", readings["angles"]["compatible"], "of 36")


if __name__ == "__main__":
    main()
