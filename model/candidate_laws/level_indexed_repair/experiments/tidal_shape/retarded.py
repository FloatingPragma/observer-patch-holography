"""Direct flat-space null intersections with moving probes. No series in the solver."""
from decimal import Decimal as D, localcontext
from runpy import run_path
from pathlib import Path

T = run_path(str(Path(__file__).with_name("clock_three.py")))
dot, diff, scale = (T[k] for k in ("dot", "diff", "scale"))


def direct(route, size, x, v, t0):
    t = t0
    for i, j in zip(route, route[1:]):
        delta = scale(size, diff(x[j], x[i]))
        vel = scale(size, diff(v[j], v[i]))
        r = diff(delta, scale(-t, vel))
        u = scale(size, v[j])
        c = 1 - dot(u,u)
        b = dot(u, r)
        a = dot(r, r)
        assert a > 0 and c > 0
        dt = (b + (b*b + c*a).sqrt()) / c
        assert dt > 0
        t += dt
    return (t - t0) * (1 + (t*t + t*t0 + t0*t0)/3)


def check():
    x = T["packet"]((3, -1, 2), (0, 4, 1))
    v = T["packet"]((1, 2, -2), (-1, 1, 1))
    w = T["bracket"](x, v)
    assert w == 8
    with localcontext() as ctx:
        ctx.prec = 70
        for t in (D(0), D("0.5"), D(2)):
            errors = []
            for n in (6, 8, 10, 12):
                size = D(10)**(-n)
                p = [direct(r, size, x, v, t) for r in T["ROUTES"]]
                reading = T["weighted"](p)/(4*size*size)
                errors.append(abs(reading / (w * (1 + t*t)) - 1))
            print("Direct intersections at", t, [f"{e:.3E}" for e in errors])
            assert all(y < x/90 for x, y in zip(errors, errors[1:]))
            assert errors[-1] < D("1e-9")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
