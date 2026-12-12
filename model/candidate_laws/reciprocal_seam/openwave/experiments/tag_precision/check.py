"""Independent high precision audit of the equal-delivery charged tag readings."""

from hashlib import sha256
from itertools import permutations, product
import json
import math
from pathlib import Path
import sys

from mpmath import mp

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "row_10/charged_tags"
DIGESTS = {
    "PREREG.json": "ecca71478d2eb90e5356d29c2961f268b5a945a564aa478f9a505a19938e0e7a",
    "columns.json": "de1a329310da80a6ae8880dc8835087a47ec48a875fe7d1699b08eaf4718c1d7",
    "readings.json": "9f8c2e601661dfc62394edad6916e2b35fdff4a38b47e12b76cdb815452c07f2",
}
I = range(3)


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def work(m, block, opening):
    # Each odd exchange contributes the projector on a difference of two slots.
    diag = []
    for row in block["words"]:
        square = sum(a*a for a in row["flux"])
        require(square == row["squareSum"], "flux")
        diag.append(2*opening["contrast"] + m.mpf(square)/(2*opening["kappa"]))
    h = m.diag(diag)
    for col in block["columns"]:
        targets = col["targets"]
        i, j = [k for k, v in enumerate(targets) if v != k]
        require((targets[i], targets[j]) == (j, i), "exchange")
        h[i, i] += m.mpf("0.5")
        h[j, j] += m.mpf("0.5")
        h[i, j] -= m.mpf("0.5")
        h[j, i] -= m.mpf("0.5")
    return h


def design_row(x):
    return [1-x, 2*(1-x*x), 1-4*x**3+3*x]


def solve(m, clocks, same):
    design = m.matrix([design_row(x) for x in clocks])
    require(abs(m.det(design)) > m.mpf("1e-10"), "aliased delays")
    pairs = ((design**-1)*m.matrix([[(1-x)/2 for x in row] for row in same])).T
    require(min(pairs) > m.mpf("1e-10"), "unresolved pair")
    w = m.matrix(3)
    for i, (a, b, c) in enumerate(pairs.tolist()):
        w[i, 0], w[i, 1], w[i, 2] = map(m.sqrt, (a*c/b, a*b/c, b*c/a))
    residual = max(abs(sum(w[i, j] for i in I)-1) for j in I)
    return pairs, w, residual


def assignments(m, w, old, bounds, eps):
    rows = []
    for tags, modes in product(permutations(I), repeat=2):
        entry = old[len(rows)]
        require(tags == tuple(entry["tags"]) and modes == tuple(entry["modes"]), "assignment")
        a, b, c = tags
        x, y, z = modes
        degrees = {"12": m.degrees(m.atan(m.sqrt(w[a,y]/w[a,x]))),
                   "13": m.degrees(m.asin(m.sqrt(w[a,z]))),
                   "23": m.degrees(m.atan(m.sqrt(w[b,z]/w[c,z])))}
        outside = [k for k, v in degrees.items() if not bounds[k][0] <= v <= bounds[k][1]]
        require(outside == entry["outside"], "different classification")
        error = {k: abs(v-entry["degrees"][k]) for k, v in degrees.items()}
        rows.append(dict(tags=list(tags), modes=list(modes), outside=outside,
                         degrees={k: m.nstr(v, 24) for k, v in degrees.items()},
                         missed_precision=[k for k, e in error.items() if e >= eps],
                         max_error_degrees=m.nstr(max(error.values()), 15)))
    return rows


def audit(dps):
    m = mp.clone()
    m.dps = dps

    def load(name):
        raw = (SOURCE / name).read_bytes()
        require(sha256(raw).hexdigest() == DIGESTS[name], name)
        return json.loads(raw, parse_float=m.mpf)

    plan, columns, archived = map(load, ("PREREG.json", "columns.json", "readings.json"))
    eps = plan["gates"]["precision"]
    require(eps == m.mpf("1e-10") and plan["opening"]["exchange"] == 1, "gates")
    require(plan["tracks"] == archived["runs"] and plan["release"] == columns["release"]
            == archived["release"] and columns["preregistration"] == DIGESTS["PREREG.json"], "run")
    tracks = columns["tracks"]
    require(set(tracks) == set(plan["tracks"]), "missing track")
    banks = []
    for track in tracks.values():
        zero = track["settings"][0]
        require(zero["winding"] == 0, "winding")
        for key, probe in (("send", 5), ("receive", 4)):
            bright = [(r["input"], r["arm"], r["output"]) for records in track[key]
                      for r in records if r["probe"] == probe]
            require(bright == [(i, i, i) for i in I], "bright port")
        banks.append([work(m, zero[k], plan["opening"]) for k in ("before", "flight", "after")])
    require(banks[0] == banks[1] and banks[0][0] == banks[0][2], "unequal instruments")
    charged, flight, _ = banks[0]
    _, basis = m.eigsy(charged)
    start = [basis[0, i]**2 for i in I]
    require(min(start) > eps, "launch")
    cal = plan["clock"]
    times = [(role, 2*m.acos(x)) for role, key in (("survival", "survival_only"), ("held", "reserved"))
             for x in cal[key]] + [("repeat", x*m.pi) for x in cal["extra_times_pi"]]
    samples, checks = [], []
    for (role, t), stored in zip(times, archived["equal"], strict=True):
        require(role == stored["role"], "order")
        clock = 2*abs((1+m.exp(-m.j*t/2))/2)**2-1
        transfer = m.expm(-m.j*t*flight)[3:, :3]
        effect = transfer.H*transfer
        require(m.mnorm(effect-(1-clock**2)*m.eye(3), m.inf) < eps, "unequal delivery")
        # A successful coherent probe has amplitude 1/3 at each end.
        joint = (basis.T*transfer*basis/9).T.apply(lambda z: abs(z)**2)
        joint = m.diag(start)*joint
        charged_effect = basis.T*effect*basis
        arrival = [m.re(charged_effect[i,i]) for i in I]
        cond = None if min(arrival) <= eps else m.diag(
            [81/(p*r) for p, r in zip(start, arrival)])*joint
        prior = stored["read"]
        checks.extend([abs(clock-stored["clock"]), *map(abs, joint-m.matrix(prior["joint"])),
                       *map(abs, joint-m.matrix(stored["forecast_joint"])),
                       *map(abs, m.matrix(arrival)-m.matrix(prior["arrival"])),
                       *map(abs, m.matrix(start)-m.matrix(prior["launch"]))])
        require((cond is None) == (prior["conditional"] is None), "unresolved return")
        if cond is not None:
            checks.extend(map(abs, cond-m.matrix(prior["conditional"])))
        samples.append((clock, cond, joint))
    clocks = [x for x, _, _ in samples[:3]]
    same = [[c[i,i] for i in I] for _, c, _ in samples[:3]]
    pairs, weights, mode = solve(m, clocks, same)
    norm = max(mode, max(abs(sum(row)-1) for row in weights.tolist()))
    require(norm < eps, "normalization")
    solutions = []
    for signs in product((-1, 1), repeat=4):
        frame = weights.apply(m.sqrt)
        for (i, j), sign in zip(product((1, 2), repeat=2), signs):
            frame[i,j] *= sign
        if max(map(abs, frame*frame.T-m.eye(3))) < eps:
            solutions.append(frame)
    require(len(solutions) == 1, "nonunique real frame")
    # Independent neutral overlap is consulted only after decoding.
    _, neutral = m.eigsy(flight[:3, :3])
    require(max(map(abs, (basis.T*neutral).apply(lambda x: x*x)-weights)) < eps, "overlap")
    held = []
    for x, cond, joint in samples:
        s = [1-2*v for v in pairs*m.matrix(design_row(x))]
        pred = m.matrix([[s[i] if i == j else (1-s[i]-s[j]+s[3-i-j])/2 for j in I] for i in I])
        held.extend(map(abs, m.diag(start)*pred*(1-x*x)/81-joint))
        if cond is not None:
            held.extend(map(abs, pred-cond))
    require(max(held) < eps, "held appearance or joint")
    archived_weight_error = max(map(abs, weights-m.matrix(archived["inversion"]["weights"])))
    require(max(checks) < eps and archived_weight_error < eps, "historical probability or weight")
    rows = assignments(m, weights, archived["angles"]["relabellings"],
                       plan["gates"]["pdg_table_14_7_degrees_envelope"], eps)
    changed = [row.copy() for row in same]
    ulp = m.mpf(math.ulp(float(same[1][2])))
    changed[1][2] += ulp
    old = archived["equal"][:3]
    rounded = [[r["read"]["conditional"][i][i] for i in I] for r in old]
    return dict(release=plan["release"], manifests={k: t["manifest_sha256"] for k, t in plan["tracks"].items()},
                inputs=DIGESTS, tolerance="1e-10", delays=len(times), no_arrivals=sum(c is None for _,c,_ in samples),
                clocks=[m.nstr(x, 24) for x in clocks],
                normalization_below_1e_45=bool(norm < m.mpf("1e-45")),
                predictions_below_1e_45=bool(max(held) < m.mpf("1e-45")),
                max_record_error=m.nstr(max(checks), 15), max_weight_error=m.nstr(archived_weight_error, 15),
                survival=[[m.nstr(v, 30) for v in row] for row in same],
                weights=[[m.nstr(v, 30) for v in row] for row in weights.tolist()],
                single_ulp=m.nstr(ulp, 24), perturbed_mode_error=m.nstr(solve(m, clocks, changed)[2], 15),
                rounded_mode_error=m.nstr(solve(m, [r["clock"] for r in old], rounded)[2], 15),
                compatible=sum(not r["outside"] for r in rows),
                angles_outside_precision=sum(len(r["missed_precision"]) for r in rows),
                max_degree_error=max((r["max_error_degrees"] for r in rows), key=m.mpf), assignments=rows)


def report():
    a, b = audit(60), audit(90)
    require(a == b, "unstable precision")
    return {"decimal_digits_checked": [60, 90], **b}


if __name__ == "__main__":
    result = report()
    if sys.argv[1:] == ["--verify"]:
        require(result == json.loads((HERE / "receipt.json").read_text()), "receipt")
        print("Verified the high precision control and historical precision failures.")
    else:
        print(json.dumps(result, indent=2))
