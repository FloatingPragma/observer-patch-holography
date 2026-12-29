"""Score two-contact returns after the blind reader has fixed the chart."""
import numpy as np


def _switches(keys):
    """Count each release and switch home once, even on converging paths."""
    labels, multiplicity = np.unique(keys, return_counts=True)
    return labels, int(multiplicity @ multiplicity)


def paths(edge, when, x, routes, switches, fresh, sent):
    """Read an entire panel in author order. Entry zero is the opening."""
    count, n = when.shape
    m = 3*n
    if (n not in (20, 80) or edge.shape != (m,) or x.shape != (count, m)
            or np.any(edge < 0) or np.any(edge >= m)
            or not np.array_equal(edge[edge], np.arange(m))):
        raise ValueError("Invalid contact chart or launch panel")

    # Enumerate h -> j -> l by the two possible turns at j.
    launch = np.repeat(np.arange(m), 2)
    back = edge[launch]                         # j toward h
    h, j = launch//3, back//3
    turn = np.tile([-1, 1], m)
    onward = 3*j + (back + turn) % 3           # j toward l
    relay = edge[onward]//3
    if np.any((h == j) | (h == relay) | (j == relay)):
        raise ValueError("Expected three different homes per path")

    results = []
    for r in ((2,) if n == 20 else (2, 3)):
        scheduled = when[:, h] == r
        eligible = scheduled & (when[:, j] == r)
        turned = eligible & (routes[:, j, r+1] == turn)
        run, path = np.nonzero(turned & (routes[:, relay, r+2] == 0))
        remote = relay[path]
        keys = n*run + remote
        distinct, weight2 = _switches(keys)
        proposal = x[run, launch[path]]
        prediction = proposal * switches[run, remote, r+2]

        # The B detector at j is read before conditioning on j's last turn.
        early = fresh[run, onward[path], r+2]
        appointed = fresh[run, onward[path], r+3]
        keep = routes[run, j[path], r+3] == -turn[path]
        sharp = sent[run[keep], back[path[keep]], r+3]
        used, sharp_weight2 = _switches(keys[keep])
        live = sharp * prediction[keep]
        fixed = -sharp * proposal[keep]
        results.append(dict(
            r=r, paths=int(scheduled.size), scheduled=int(scheduled.sum()),
            eligible=int(eligible.sum()), turned=int(turned.sum()), reflected=int(run.size),
            b_distinct=int(distinct.size), b_weight2=weight2,
            early_sum=int((prediction*early).sum()), b_sum=int((prediction*appointed).sum()),
            sharp=int(sharp.size), sharp_distinct=int(used.size), sharp_weight2=sharp_weight2,
            sharp_plus=int((switches[used//n, used % n, r+2] == 1).sum()),
            live_matches=int((live == 1).sum()), fixed_matches=int((fixed == 1).sum()),
            sharp_live_sum=int(live.sum()), sharp_fixed_sum=int(fixed.sum())))
    return results
