"""The first two rotations combine before a separate terminal read."""

import json
import sys
from flint import acb_mat, arb, ctx
from ....unison_reply import front, packet
from ...elapsed import inverse as inv
from ...elapsed.ambiguity import projectors, pulse, diag, adj, advance
from . import runs


def path(m, w, lab, lo, hi, home, detector):
    """Only ordered contact words, address chart and the two opening readings."""
    index = {tuple(row): k for k, row in enumerate(m.pair)}
    gains = front._gains(m, w, lab)
    q = {p: projectors(p) for p in set(m.port)}
    site = home
    routes = []
    rotations = []
    for k in range(3):
        turns = [
            pulse(q[p], (arb(float(lo[k, e])) - arb(float(hi[k, e]))) / arb(12).sqrt())
            for e, p in enumerate(m.port)
        ]
        if k == 0:
            U = turns
            E = [acb_mat(5, 5) for _ in U]
        j = 0
        M = diag([1] * 5)
        route = [site]
        while j < 3:
            target = int(lab[k, site, j])
            e = index[min(site, target), max(site, target)]

            def directed(op):
                return op if site < target else adj(op)

            M = directed(turns[e]) * M
            if gains[k, e]:
                if k == 0 and (j != 0 or m.port[e] != 1 or lab[k, target, -1] != site):
                    raise ValueError("first leg")
                M = directed(U[e]) * M
                j = lab[k, target].tolist().index(site)
                site = target
                route.append(site)
            j += 1
        row = w[k, site]
        read = bool((row // 27 != row // 3 % 3).any() and row[-1] // 3 % 3 == 1)
        routes.append(route)
        if read != (k == 2) or (k < 2 and row[-1] // 3 % 3 != 2):
            raise ValueError("different path or reset")
        rotations.append(M)
        if k < 2:
            U, E = advance(m, U, E, gains[k])

    if len(routes[0]) != 2 or routes[1][-1] != home or site != detector:
        raise ValueError("different journey")
    # The first transport commutes with the free turn.
    return inv.model([rotations[1] * rotations[0], rotations[2]], site), routes


def binning(p):
    n = 2**runs.N
    k = int((n * p).floor().unique_fmpz())
    return (k / n, (k + 1) / n)


def forecast():
    measurements = runs.brackets(False)
    rows = {}
    with ctx.workprec(144):
        for seed, home, detector, (i, t, _) in runs.panel():
            setup, routes = path(
                front.field.layout(i),
                front._words(i)[:3],
                t["lab"][:3],
                t["lo"][:3],
                t["hi"][:3],
                home,
                detector,
            )
            training = [measurements[seed, home, j] for j in range(3)]
            obs = inv.measurement(training)
            nominal = inv.probabilities(setup, 2, 1)
            if any(
                not a < p < b for (a, b), p in zip(training, nominal[:3], strict=True)
            ):
                raise ValueError("incompatible nominal")
            cover = inv.cover(setup, obs, depth=15)
            # Arithmetic control only, injecting a loss of 0.01.
            shifted = inv.probabilities(setup, arb(199) / 100, 1)
            shiftcover = inv.cover(
                setup, inv.measurement([binning(p) for p in shifted[:3]]), depth=15
            )
            rows[str(seed)] = dict(
                origin=home,
                detector=detector,
                paths=routes,
                training=training,
                nominal=[inv.bounds(p) for p in nominal],
                sinusoid=inv.bounds(obs[2]),
                intact=cover["out"],
                terminal=cover["back"],
                cells=cover["boxes"],
                shifted_return=shiftcover["out"],
            )
    return dict(receipt=packet.digest(runs.BOOK), rows=rows)


def check():
    f = runs.HERE / "forecast.json"
    saved = json.loads(f.read_bytes())
    if saved["receipt"] != packet.digest(runs.BOOK):
        raise ValueError("training archive")
    held = runs.brackets(True)
    rows = {}
    for (seed, a, j), (lo, hi) in held.items():
        p = saved["rows"][str(seed)]
        x, y = p["nominal"][3]
        rows[str(seed)] = dict(
            held=[lo, hi],
            origin=a,
            phase=j,
            nominal=lo < x <= y < hi,
            overlaps=lo < p["sinusoid"][1] and hi > p["sinusoid"][0],
        )
    return dict(forecast=packet.digest(f), receipt=packet.digest(runs.HOLD), rows=rows)


if __name__ == "__main__":
    if sys.argv[1] not in ("train", "check"):
        raise ValueError("command")
    print(
        json.dumps(
            forecast() if sys.argv[1] == "train" else check(), indent=1, allow_nan=False
        )
    )
