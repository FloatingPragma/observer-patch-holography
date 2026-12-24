"""Observer count charts in Loom. Use only verified active ancestry, no seal steps."""
import json

import numpy as np

from ..unison.versions import hashes
from ..unison_dwell.read import receive
from .journal_range import active_chain
from .law import BOOKINGS, HERE


def counts(parents, writes):
    """First inclusion of each header ancestor in each row. -1 means censored."""
    seen = np.eye(len(parents), dtype=bool)
    d = np.where(seen, 0, -1)
    for t in range(1, writes+1):
        now = seen[parents].any(axis=1)
        d[now & ~seen] = t
        seen = now
        if seen.all():
            break
    if not np.array_equal(d, d.T):
        raise ValueError("asymmetric first receipts")
    return d


def confirmed(d, anchors, observer):
    """Earliest ancestry containing the intermediate receipts at all anchors."""
    route = d[anchors]
    back = d[observer, anchors, None]
    return np.where(((route < 0) | (back < 0)).any(axis=0), -1,
                    (route+back).max(axis=0))


def coverage(d, anchors, t):
    def curve(first):
        return np.bincount(first[(first >= 0) & (first <= t)], minlength=1).cumsum().tolist()
    return {str(h): dict(headers=curve(d[h]), via_four=curve(confirmed(d, anchors, h)))
            for h in (0, len(d)-1)}


def views(d, anchors):
    """Find fixed-side observers and check the inside-out inverse on every report."""
    x = d[anchors].T
    v = x[:, 1:]-x[:, :1]
    sides = {"+": [], "-": []}
    for h, y in enumerate(x):
        z = x-y
        for side in (1, -1):
            if np.array_equal((side*z).max(axis=1), d[h]) and (np.abs(z) <= d[h, :, None]).all():
                w = np.column_stack([np.zeros(len(v), int), v-v[h]])
                low, high = w.min(axis=1), w.max(axis=1)
                base = d[h]-high if side == 1 else -d[h]-low
                if (high-low > 2*d[h]).any() or not np.array_equal(y+base[:, None]+w, x):
                    raise ValueError("inverse")
                sides["+" if side == 1 else "-"].append(h)
    return dict(anchors=list(map(int, anchors)), sides=sides,
                codes=len(np.unique(x, axis=0)), positions=len(np.unique(v, axis=0)))


def panel(n, h, r):
    return [h, (h-1+r) % n, (h+n//3+3*r) % n, (h+2*n//3+7*r) % n]


def atlas(d):
    """Descriptive search on the full table. No use in either held test."""
    n, base = len(d), 2*int(d.max())+1
    offsets, ready = [], []
    for h in range(n):
        for r in range(n):
            ids = panel(n, h, r)
            if len(set(ids)) != 4:
                continue
            a, b, c = d[ids[1:]]-d[h]
            # Differences are bounded by (base-1)/2. Balanced digits are unique.
            if len(np.unique((a*base+b)*base+c)) == n:
                offsets.append(r)
                ready.append(int(confirmed(d, ids, h).max()))
                break
        else:
            raise ValueError("no injective panel")
    return dict(offsets=offsets, last_confirmation=max(ready))


def holdout(x, anchors):
    """Only four rows admitted here. The returned pair indices exclude every anchor."""
    ids = np.setdiff1d(np.arange(len(x)), anchors)
    i, j = (ids[k] for k in np.triu_indices(len(ids), 1))
    diff = np.abs(x[i]-x[j])
    shifted = x.copy()
    shifted[ids] = x[np.roll(ids, len(ids)//2)]
    return i, j, dict(four=diff.max(axis=1), three=diff[:, :3].max(axis=1),
                      reassigned=np.abs(shifted[i]-shifted[j]).max(axis=1),
                      upper=(x[i]+x[j]).min(axis=1))


def score(d, anchors):
    i, j, predictions = holdout(d[anchors].T, anchors)
    actual = d[i, j]
    if (predictions["four"] > actual).any() or (predictions["upper"] < actual).any():
        raise ValueError("triangle failure")
    def errors(v):
        return dict(exact=int(sum(v == actual)), absolute_error=int(np.abs(v-actual).sum()))
    return dict(pairs=len(i), tight=int(sum(predictions["four"] == predictions["upper"])),
                **{k: errors(v) for k, v in predictions.items() if k != "upper"})


def seven(d, star, far):
    """Search the theorem's pattern with the supplied appointment order held fixed."""
    a, b, c = star[1:]
    D = int(d[0, far])
    if not (np.all(d[star[1:], far] == D-1) and
            np.array_equal(d[np.ix_(star, star)], [[0,1,1,1], [1,0,2,2],
                                                    [1,2,0,2], [1,2,2,0]])):
        raise ValueError("five observers")
    delays = d[[a,b,c]]-d[0]
    xs = np.flatnonzero((delays == np.array([-1,1,1])[:, None]).all(axis=0))
    ys = np.flatnonzero((delays == np.array([1,-1,-1])[:, None]).all(axis=0))
    for x in xs:
        A, B = int(d[0,x]), int(d[far,x])
        for y in ys:
            C, G = int(d[0,y]), int(d[far,y])
            if 2*(A-B) > D-C+G and D+C > G:
                ids = [*star, far, int(x), int(y)]
                return dict(ids=ids, table=d[np.ix_(ids, ids)].tolist(),
                            D=D, A=A, B=B, C=C, G=G)
    raise ValueError("no witness")


def euclidean(w):
    """Exact integer checks for the six-home alternative and seven-home obstruction."""
    D, A, B, C, G = [w[k] for k in "DABCG"]
    h = {11: 450, 23: 200}[D]
    pos = [[0,0], [9995,0], [h,9000], [h,-9000], [10000*D-9990,0], [10000*A-10,0]]
    for i, p in enumerate(pos):
        for j, z in enumerate(pos[:i]):
            n = w["table"][i][j]
            s = sum((a-b)**2 for a, b in zip(p, z))
            if not (10000*(n-1)+4)**2 < s < (10000*n-4)**2:
                raise ValueError("planar interval")
    if not (G == 1 and B <= A-1 and B+1 <= C-1):
        raise ValueError("four-point obstruction")
    return dict(six_xy_times_10000=pos, seven_excluded=True)


def mesh(d, star, wide):
    far = int(d[0].argmax())
    narrow = views(d, star)
    if far not in narrow["sides"]["-"]:
        raise ValueError("negative side missing")
    w = seven(d, star, far)
    degree = (d == d.max()).sum(axis=1)
    if degree.max() != 1:
        raise ValueError("maximum pairs share a home")
    return dict(homes=len(d), diameter=int(d.max()), disjoint_maxima=int(degree.sum()//2),
                star=narrow, wide=views(d, wide), witness=w, euclidean=euclidean(w),
                held=score(d, wide))


def forward(parents, payload, roots, star):
    """Fit the star on a prefix alone. Withhold a later far-home version."""
    n = len(parents)
    frozen = None
    # Stop the calibration scan at first complete star confirmation at home 0.
    seen = np.eye(n, dtype=bool)
    row = np.where(seen[0], 0, -1)
    for k in range(1, len(roots)):
        if seen[star[1:]].all() and seen[0].all():
            frozen = k
            break
        seen = seen[parents].any(axis=1)
        row[seen[0] & (row < 0)] = k
    if frozen is None or frozen+1 >= len(roots):
        return None
    start = frozen+1
    far = int(row.argmax())
    pred = row[far]-row
    # Independent sensitivity check on actual later bytes. No extra sent signal.
    changed = roots[start].copy()
    changed[far, 0] ^= 1
    actual = np.full(n, -1)
    for t in range(start, len(roots)):
        if t > start:
            changed = hashes(changed[parents], payload[t-1])
        actual[(actual < 0) & (changed != roots[t]).any(axis=1)] = t-start
        if (actual >= 0).all():
            break
    limit = len(roots)-1-start
    ids = np.delete(np.arange(n), far)
    def errors(lag):
        return int(np.sum(np.where(lag <= limit, lag, -1) != actual[ids]))
    return dict(prefix=frozen, source=far, later_version=start, last_lag=limit,
                receivers=len(ids), arrivals=int(sum(actual[ids] >= 0)),
                errors=errors(pred[ids]), reversed_source_errors=errors(row[ids]),
                reassigned_errors=errors(pred[np.roll(ids, len(ids)//2)]))


def run():
    manifest = json.loads((HERE/"manifest.json").read_bytes())
    result = dict(levels={}, deliveries={})
    tables = {}
    for level, seed in BOOKINGS:
        key = f"L{level}-{seed}"
        info, tape, signs, receipts = receive(HERE/"records"/key)
        if receipts != manifest[key]["receipts"]:
            raise ValueError("different delivery")
        digest = receipts[0]["active_sha256"]
        parents, payload, roots = active_chain(info, tape, signs, digest)
        n, t = len(parents), len(payload)
        d = counts(parents, t)
        star = parents[0].tolist()
        wide = [0, n-1, n//3, 2*n//3]
        complete = bool((d >= 0).all())
        if complete:
            chart = mesh(d, star, wide)
            if not np.array_equal(tables.setdefault(str(level), d), d):
                raise ValueError("different first receipts")
            if result["levels"].setdefault(str(level), chart) != chart:
                raise ValueError("changed chart at fixed mesh")
        result["deliveries"][key] = dict(active_sha256=digest, writes=t, complete=complete,
            wide=coverage(d, wide, t), forward=forward(parents, payload, roots, star))
    for level, chart in result["levels"].items():
        chart["atlas"] = atlas(tables[level])
    return result


if __name__ == "__main__":
    (HERE/"inside_out.json").write_text(json.dumps(run(), indent=2, allow_nan=False)+"\n")
