"""Delayed Weave comparisons on unlaunched active records. See TRANSPORT.md."""
import json

import numpy as np

from ..chime import ports
from ..unison.round_screen import geometry, law as arc
from ..unison_dwell import read
from . import field, hands, law


def carried(info, tape, signs):
    """Predict all transported signs after one or more preceding quiet writes."""
    dz = tape["lo"] - tape["hi"]
    stripped = dict(lo=dz, hi=np.zeros_like(dz))
    move = hands.paths(info, stripped, signs != 0)
    stay = hands.paths(info, stripped, signs != 0, carry=False)
    rows = [(m, l) for m, l in zip(move, stay, strict=True)
            if m.age >= 2 and m.start != m.end]
    if not rows:
        return np.empty((0, 6))
    active, local = zip(*rows)
    for m, l in rows:
        if (m.write, m.end) != (l.write, l.end) or len(m.angles) <= 3*(m.age-1):
            raise ValueError("inconsistent paths")
    def change(transform):
        return hands.probability([
            m._replace(angles=transform(m.angles, 3*(m.age-1))) for m in active])
    return np.column_stack([
        [signs[m.write-1, m.end] > 0 for m in active],
        hands.probability(active), change(lambda a, k: a[k:]),
        change(lambda a, k: a[:k][::-1]+a[k:]),
        hands.probability(local), [m.age for m in active]])


def hand_score(rows):
    obs = rows[:, 0] > 0
    out = dict(n=len(obs), plus=int(obs.sum()))
    p = np.where(obs[:, None], rows[:, 1:5], 1-rows[:, 1:5])
    if np.any(p <= 0):
        raise ValueError("zero probability observation")
    ll = np.log(p).sum(axis=0)
    out["logp"] = float(ll[0])
    out["log_advantage"] = dict(zip(("forget_earlier_ports", "reverse_earlier", "stay"),
                                    (ll[0]-ll[1:]).tolist()))
    return out


def split(G, eig, drives):
    """Immediate, later near and later distant rate predictions for each drive.

    Near means at distance 0 or 1 from at least one source corner.
    Take all responses first, then subtract the near columns by impulse.
    """
    h = arc.H
    lam, V = eig
    t, _, channels = drives.shape
    current = np.stack([d @ G for d in drives.transpose(2, 0, 1)], axis=-1)
    full = np.empty_like(current)
    x = p = np.zeros((G.shape[1], channels))
    K = (V * lam) @ V.T
    for i in range(t):
        p = p - h * (K @ x) + current[i]
        x = x + h*p
        full[i] = p
    # F_l is the rate at lag l from a unit impulse in the eigenmode.
    F = np.ones((max(2, t), len(lam)))
    F[1] -= h*h*lam
    for k in range(2, t):
        F[k] = (2-h*h*lam)*F[k-1] - F[k-2]
    near = np.zeros_like(current)
    support = G != 0
    adjacent = support.T @ support
    targets = support @ adjacent
    E = G @ V
    # Skip lag zero, already in current. Work on active edges only.
    for edge in np.flatnonzero(np.any(drives != 0, axis=(0, 2))):
        j = np.flatnonzero(targets[edge])
        response = F[1:t] @ (V[j] * E[edge]).T
        for i in np.flatnonzero(np.any(drives[:-1, edge] != 0, axis=1)):
            near[i+1:, j] += response[:t-1-i, :, None] * drives[i, edge]
    far = full - current - near
    far[:2] = 0.  # exact support
    return np.concatenate([current, near, far], axis=2)


def gram(eig, Y):
    """Whiten the raw rate and each predictor using only the rate marginal."""
    lam, V = eig
    h, s = arc.H, arc.S
    noise = 1/(2*s)
    x = p = np.zeros(Y.shape[1:])
    xx = pp = np.full(len(lam), 1.5)
    xp = np.zeros_like(lam)
    out = np.zeros((Y.shape[-1], Y.shape[-1]))
    for i, y in enumerate(Y):
        # Two consecutive half kicks coincide between rates.
        a = -h*lam*(1 if i else .5)
        p = p + a[:, None]*x
        pp = pp + 2*a*xp + a*a*xx + (s/2 if i else s/4)*lam
        xp = xp + a*xx
        innovation = V.T @ y - p
        var = pp + noise
        if np.any(var <= 0):
            raise ValueError("nonpositive innovation variance")
        residual = innovation / var[:, None]
        out += innovation.T @ residual
        x = x + xp[:, None]*residual
        p = p + pp[:, None]*residual
        xx = xx - xp*xp/var
        xp = xp * noise/var
        pp = pp * noise/var
        x = x + h*p
        xx = xx + 2*h*xp + h*h*pp + s/2
        xp = xp + h*pp
    return out


def rate_score(M, n):
    """Profile signed remote gain with the other five columns unrestricted."""
    cov = np.linalg.inv(M[1:, 1:])
    beta = cov @ M[1:, 0]
    se = np.sqrt(np.diag(cov))
    # Column pairs are marked, ordinary at each of the three ranges.
    r = np.array([1., -1., 0., -1., 0., -1., 0.])
    cost = float(r @ M @ r)
    result = dict(n=n, beta=beta.tolist(), se=se.tolist(), chi2=cost,
                  z_chi2=(cost-n)/np.sqrt(2*n),
                  drop_far_signed_refit_nats=float(.5*(beta[4]/se[4])**2))
    alternatives = {"erase": (0, 0), "reverse": (1, 0), "ordinary": (0, -1)}
    result["log_advantage"] = {}
    for name, pair in alternatives.items():
        v = r.copy()
        v[-2:] = pair
        result["log_advantage"][name] = float((v @ M @ v - cost)/2)
    return result


def face(log, center):
    """Oriented dual face starting at the least home. Either orientation works."""
    ring = {i for i, f in enumerate(log["faces"]) if center in f}
    route = [min(ring)]
    while len(route) < len(ring):
        route.append(min((set(log["neighbors"][route[-1]]) & ring) - set(route)))
    if route[0] not in log["neighbors"][route[-1]]:
        raise ValueError("broken face")
    return list(zip(route, route[1:]+route[:1], strict=True))


def wilson(log, tape, center=0, epsilon=0.):
    """Test candidate link interpretation, including noncrossing contacts.

    epsilon perturbs the ring along its traceless block generator only for
    the finite-difference test of the Wilson gradient.
    """
    _, pairs, idx, port = law.setup(log)
    oriented = {pair: (k, 1) for pair, k in zip(map(tuple, pairs), idx, strict=True)}
    oriented.update({(b, a): (k, -1) for (a, b), (k, _) in list(oriented.items())})
    z = np.sqrt(arc.S)/2 * (tape["lo"]-tape["hi"])
    ring = face(log, center)
    direction = dict(oriented[e] for e in ring)
    neighbours = {v for a, _ in ring for v in log["faces"][a]}
    force, energy = np.zeros(len(z)), np.zeros(len(z))
    q = None
    for f in sorted(neighbours):
        walk = face(log, f)
        loop = np.eye(5)
        overlap = 0
        for edge in walk:
            index, sign = oriented[edge]
            c = sign * direction.get(index, 0)
            overlap += c
            u = ports.pulse(port[index], sign*z[:, index, None, None])
            if epsilon and c:
                u *= np.exp(1j*epsilon*c*np.array([2, 2, 2, -3, -3])/5)
            loop = u @ loop
        tr3 = np.trace(loop[:, :3, :3], axis1=1, axis2=2)
        tr2 = np.trace(loop[:, 3:, 3:], axis1=1, axis2=2)
        A = len(walk)/6
        energy += (1-(tr3+tr2).real/5)/A
        force += overlap*(2*tr3.imag-3*tr2.imag)/(5*A)
        if f == center:
            q = np.linalg.det(loop[:, :3, :3])**5
    if q is None:
        raise ValueError("missing central face")
    return q, force, energy


def link_score(log, tape):
    q, force, _ = wilson(log, tape)
    predicted = q[1:-1]**2 * q[:-2].conj() * np.exp(-5j*arc.H**2 * force[1:-1])
    errors = np.abs(q[2:]-predicted)
    return dict(corner=0, triples=len(errors), first=float(errors[0]),
                minimum=float(errors.min()), mean_square=float(errors @ errors / len(errors)))


def run():
    manifest = json.loads((law.HERE / "manifest.json").read_bytes())
    trials, signs_by_key = {}, {}
    for key, entry in manifest.items():
        info, tape, signs, checks = read.receive(law.HERE / "records" / key)
        if checks != entry["receipts"]:
            raise ValueError("different preparation")
        flux, marked = field.reports(info, tape, signs)
        G, m2 = read.matrices(geometry.chart(info["faces"]))
        eig = np.linalg.eigh(G.T @ G + m2*np.eye(G.shape[1]))
        inputs = split(G, eig, np.stack([marked, flux], axis=2))
        rate = tape["rate"][:, :, 1]
        panel = np.concatenate([rate[..., None], inputs], axis=2)
        signs_by_key[key] = carried(info, tape, signs)
        trials[key] = dict(sha=checks[0]["active_sha256"], writes=len(signs),
                           n=rate.size, gram=gram(eig, panel).tolist(),
                           wilson=link_score(info, tape),
                           hand=hand_score(signs_by_key[key]))
    def scores(keys):
        data = np.concatenate([signs_by_key[k] for k in keys])
        M = np.sum([trials[k]["gram"] for k in keys], axis=0)
        return dict(hand=hand_score(data), age_4_up=hand_score(data[data[:, -1] >= 4]),
                    rate=rate_score(M, sum(trials[k]["n"] for k in keys)))
    first = [k for k in trials if k.startswith("L1-")]
    second = [k for k in trials if k.startswith("L2-")]
    longest = max(second, key=lambda k: trials[k]["writes"])
    return dict(trials=trials, levels=dict(L1=scores(first), L2=scores(second)),
                longest=longest, shorter=scores([k for k in second if k != longest]))


if __name__ == "__main__":
    result = run()
    (law.HERE / "transport.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(result["levels"], result["shorter"])
