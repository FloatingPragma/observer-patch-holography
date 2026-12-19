"""An electric survey of charge tracks, including returns to the departure home."""
import json

import numpy as np

from . import charged_flight as cf, clock, overlap_power


def journeys(info, signs):
    """Match the first revisit after each restart, using no sign outcome."""
    rows, _ = cf.traces(info, signs)
    owners = {i:(q-1, []) for i, q in enumerate(info["initial_loads"]) if q != 1}
    turns = []
    for t in range(len(signs)):
        changed = {r["origin"]:r for r in rows[(rows["write"] == t+1) & (rows["opening"] != 0)]}
        after = {}
        for u, (mark, path) in owners.items():
            r = changed.get(u)
            if r is not None and r["closing"] == 0:
                continue
            v = u if r is None else int(r["end"])
            if r is not None and (r["opening"] != mark or r["closing"] != mark):
                raise ValueError("different charge")
            if u != v and v in path:
                start = path.index(v)
                away = path[start:]+[u]
                turns.append((mark, t+1-len(away), t+1, away))
                path = []
            else:
                path.append(u)
            if v in after:
                raise ValueError("two charges share a destination")
            after[v] = (mark, path)
        owners = after
    if {u:q for u,(q,_) in owners.items()} != {
            i:q-1 for i,q in enumerate(info["final_loads"]) if q != 1}:
        raise ValueError("lost track")
    return turns


def meeting_mask(info):
    """Flag the opening home of each charge that meets its like in a write."""
    mesh = clock.reader.layout(info)
    words = clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    source = np.tile(np.arange(mesh.n), (info["passes"], 1))
    touched = np.zeros_like(source, bool)
    for group in mesh.visits:
        left, right = mesh.pair[group].T
        code = words[left, :, mesh.slot[group, 0]].T
        a, b = code//27, code//9 % 3
        t, k = np.nonzero((a == b) & (a != 1))
        touched[t, source[t, left[k]]] = True
        touched[t, source[t, right[k]]] = True
        t, k = np.nonzero((a != code//3 % 3) & ((a+b) % 2 == 1))
        i, j = left[k], right[k]
        source[t, i], source[t, j] = source[t, j], source[t, i]
    return touched


def combine(data):
    """Minimum covariance linear combination at each origin write."""
    x, y, u = (data[k] for k in ("X", "Y", "U"))
    w = np.linalg.solve(u+6*np.eye(len(u)), u)
    return x+(y-x) @ w, 6*w


def weights(shape, turns):
    """Home minus travelling rate, with the shared departure cancelled."""
    a = np.zeros(shape)
    for _, i, j, path in turns:
        if j-i != len(path) or len(path) < 2:
            raise ValueError("incomplete trip")
        a[i:j, path[0]] += 1
        a[np.arange(i, j), path] -= 1
    return a


def factors(kind):
    if kind == "endpoint":
        return [(1., 1/48)]
    if kind == "integrated":
        nodes, w = np.polynomial.legendre.leggauss(32)
        s = (1+nodes)/2
        return list(zip(w/2, s*s/(24*(1+s*s)), strict=True))
    raise ValueError("unrecognized survey")


def local(z, blocks, kind):
    """Unbiased estimate and its observed derivative for every selected triple."""
    if kind == "curvature":
        return (np.trace(blocks, axis1=1, axis2=2)-(z*z).sum(1))/18, -z/9
    values, gradient = np.zeros(len(z)), np.zeros_like(z)
    for mass, a in factors(kind):
        matrix = np.eye(3)-2*a*blocks
        if np.min(np.linalg.eigvalsh(matrix)) <= 0:
            raise ValueError("calibration too noisy")
        v = np.linalg.solve(matrix, z[:, :, None])[:, :, 0]
        term = mass*np.exp(-a*(v*z).sum(axis=1))/np.sqrt(np.linalg.det(matrix))
        values += term
        gradient -= (2*a*term)[:, None]*v
    return values, gradient


def contrast(m, v, edges, w, kind):
    t, h = np.nonzero(w)
    if not len(t):
        return dict(total=0., gradient=0., multiplicity=0., largest=0.)
    e = edges[h]
    z = m[t[:, None], e]
    blocks = v[e[:, :, None], e[:, None, :]]
    value, slope = local(z, blocks, kind)
    grad, count = np.zeros_like(m), np.zeros_like(m)
    np.add.at(grad, (t[:, None], e), w[t, h, None]*slope)
    np.add.at(count, (t[:, None], e), abs(w[t, h, None]))
    return dict(total=float(value @ w[t, h]), gradient=float(np.sum((grad @ v)*grad)),
                multiplicity=float(count.max()), largest=float(abs(z).max()))


def interval(rows, kind, denominator=400):
    total = sum(r["total"] for r in rows)
    gradient = sum(r["gradient"] for r in rows)
    copies = max(r["multiplicity"] for r in rows)
    if kind == "curvature":
        hessian, price = 1/9, 1.5
    else:
        hessian = sum(mass*2*a/(1-4*a)**2.5 for mass, a in factors(kind))
        price = .5 if kind == "endpoint" else .25
    limit = 2*copies*hessian
    radius = gradient/(2*price)+(price+limit)*np.log(denominator)
    return dict(total=total, gradient=gradient, copies=copies, hessian=float(limit),
                lower=float(total-radius), upper=float(total+radius))


KINDS = ("curvature", "endpoint", "integrated")


def phase_limit(m, v, edges, turns):
    """Bound each arm's total squared mean, counting only periods apart."""
    blocks = v[edges[:, :, None], edges[:, None, :]]
    if np.linalg.eigvalsh(blocks).max() > .55:
        raise ArithmeticError("different three-contact calibration")
    power = (m[:, edges]**2).sum(axis=2)
    costs, delays = [], []
    for _, i, j, path in turns:
        places = np.array(path)
        away = places != places[0]
        t = np.arange(i, j)[away]
        for h in (places[0], places[away]):
            energy = (np.sqrt(power[t, h].sum())+4.5*np.sqrt(.55))**2
            costs.append(float(energy))
            delays.append(float(-len(t)*np.expm1(-energy/(48*len(t)))))
    return dict(energy=max(costs), delay=max(delays))


def survey(key):
    info, _, signs = cf.delivery(key)
    data = overlap_power.receive(key, cf.bookings()[key])
    turns = journeys(info, signs)
    edges = np.nonzero(data["D"])[1].reshape(len(data["D"]), 3)
    m, v = combine(data)
    if np.linalg.eigvalsh(v)[-1] > 2:
        raise ValueError("wrong covariance")
    views = {}
    touched = meeting_mask(info)
    clear = [r for r in turns if not touched[np.arange(r[1], r[2]), r[3]].any()]
    panels = dict(all=turns, vacancy=[r for r in turns if r[0] == -1],
                  double=[r for r in turns if r[0] == 1], clear=clear,
                  after_five=[r for r in clear if r[1] >= 5])
    for name, trips in panels.items():
        w = weights(signs.shape, trips)
        views[name] = dict(count=len(trips), away=sum(j-i-path.count(path[0]) for _,i,j,path in trips),
                           estimate={kind:contrast(m, v, edges, w, kind) for kind in KINDS})
    views["controls"] = {
        label:contrast(z, c, edges, weights(signs.shape, turns), "endpoint")["total"]
        for label, z, c in [("loops", data["X"], data["U"]),
                            ("electric", data["Y"], 6*np.eye(len(v)))]}
    views['limit'] = phase_limit(m, v, edges, turns)
    return views


def report():
    runs = {k:survey(k) for k in cf.bookings()}
    pooled = {}
    for name in ("all", "vacancy", "double"):
        parts = [d[name] for d in runs.values()]
        pooled[name] = dict(count=sum(p["count"] for p in parts), away=sum(p["away"] for p in parts),
                            largest=max(p["estimate"]["endpoint"]["largest"] for p in parts),
                            **{k:interval([p["estimate"][k] for p in parts], k) for k in KINDS})
    checks = {k:sum(r["controls"][k] for r in runs.values()) for k in ("loops", "electric")}
    limit = {k:max(r["limit"][k] for r in runs.values()) for k in ("energy", "delay")}
    omega = clock.LOW*clock.RHO
    count = pooled["all"]["count"]
    if (count != 407 or limit["energy"] > 120 or omega*limit["delay"] >= np.pi):
        raise ArithmeticError("recheck the family size and phase bound")
    for kind in ("endpoint", "integrated"):
        lower = pooled["all"][kind]["lower"]-1.e-8
        if lower > 0:
            floor = (omega*lower)**2/(4*count)
            pooled["all"][kind].update(log_floor=float(floor),
                                       batches=int(np.ceil(np.log(20)/floor)))
    # Retain the original three-panel calculation. For the enlarged
    # comparison charge all thirty tails, including the two subsets.
    sensitivity = {}
    for name in ("all", "vacancy", "double", "clear", "after_five"):
        parts = [d[name] for d in runs.values()]
        sensitivity[name] = dict(count=sum(p["count"] for p in parts), **{
            k:interval([p["estimate"][k] for p in parts], k, 700) for k in KINDS})
    return dict(pooled=pooled, controls=checks, limit=limit, histories=runs,
                sensitivity=sensitivity)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
