"""Check the frequency transfer using the two local electric prices."""

import argparse
import json

from flint import arb
import numpy as np

from .. import line
from . import experiment as e, fringes as f

OUTPUT = e.HERE / "work.json"
SEED = 202612171953
CASES = {"clock": (1, 0), "up": (5, -1), "down": (5, -2)}


def run(root=None):
    rng = np.random.default_rng(SEED)
    jobs = [dict(tag=tag, background=4, initial=[field], order=[0])
            for tag, field in CASES.values()]
    stream = line.collider(root, jobs) if root else (line.oph(job) for job in jobs)
    out = {}
    for (name, (_, field)), job, group in zip(CASES.items(), jobs, stream, strict=True):
        sector = line.sector(job)
        assert sector.words[0][0] == job["tag"]
        after, = sector.fluxes[1]
        one, = group
        rates = np.array([abs(np.linalg.matrix_power(one, n)[1, 0])**2 for n in (1, 2, 1025)])
        hits, = f.sample(rng, np.rint(f.GRID*rates[None, :]).astype(np.int64))
        out[name] = dict(before=field, after=after, hits=hits.tolist())
    return dict(seed=SEED, trials=f.N, rows=out)


def recover(row, n):
    first, second, late = [arb(k)/n + arb(0, (arb(20)/n).sqrt()+arb("7e-11"))
                           for k in row["hits"]]
    w = (second/(4*first)).sqrt().acos()
    g = w*first.sqrt()/w.sin()
    u = (w*w-g*g).sqrt()
    change = row["after"]**2-row["before"]**2
    if not (u > 0 and late.overlaps((g*(1025*w).sin()/w)**2)):
        raise ValueError("The contact fails the two-level response.")
    return g, u, arb(abs(change))/18


def comparison(data, b):
    # The well resolved marker contact sets the electric conversion. The
    # much smaller clock shift and the reversed field must agree with it.
    clock, up, down = [recover(data["rows"][k], data["trials"]) for k in CASES]
    g, u, price = up
    if not all(g.overlaps(x) and (u/price).overlaps(y/z) for x, y, z in (clock, down)):
        raise ValueError("No common exchange and price calibration.")
    w = (g*g+u*u).sqrt()
    t = g*w.sin()/w
    r = (1-t*t).sqrt()
    h = (b-2)*u + 2*(u*w.tan()/w).atan()
    mu = 2*(r*(h/2).sin()).asin()
    # Differentiate at the same gates. The derivative is the sum of
    # instantaneous generator expectations along an eigenmode.
    dr = -t*g*w.cos()/r
    dh = (b-2)*u + 2*u/(r*r)
    action = (2*dr*(h/2).sin() + r*dh*(h/2).cos())/(mu/2).cos()
    factor = price/(2*u)
    return dict(exchange=g, detuning=u, conversion=factor, gap=mu, tick=2*b*clock[1],
                phase_price=mu*factor/b, action_price=action*factor/b)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ldc")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.write and not args.ldc:
        parser.error("Use a Collider checkout to generate the record.")
    data = run(args.ldc)
    if args.write:
        OUTPUT.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8", newline="\n")
    else:
        assert data == json.loads(OUTPUT.read_bytes())
    for b in (3, 4, 5, 7):
        print(b, {k: v.str(8, more=True) for k, v in comparison(data, b).items()})
