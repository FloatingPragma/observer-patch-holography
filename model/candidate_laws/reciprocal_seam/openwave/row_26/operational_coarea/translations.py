"""Exact dual certificates on all translated exchange masks of radii one to three."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path

from sympy import Matrix

from .measure import HERE, HOME, acquire, linear, report, require


# These short lists are computational witnesses selected on the known data.
# Every identity they assert is checked on all 132 columns.
WITNESSES = {
    1: [
        (1597173317, 2),
        (1597173349, 1),
        (1597173351, 2),
        (1597173354, 2),
        (1597173357, 1),
        (1597173357, 2),
        (1597173359, 2),
        (1597173363, 2),
        (1597173365, 2),
        (1597173370, 2),
    ],
    -1: [
        (1597173349, 2),
        (1597173351, 3),
        (1597173354, 3),
        (1597173357, 2),
        (1597173359, 3),
        (1597173365, 3),
        (1597173370, 3),
        (1597173358, 3),
        (1597173373, 3),
        (1597173365, 2),
    ],
}


class Span:
    """Present each query as a rational combination of actual rows, or reject."""

    def __init__(self, rows):
        indices = Matrix(list(rows.values())).T.rref()[1]
        self.keys = [list(rows)[i] for i in indices]
        self.basis = Matrix([rows[k] for k in self.keys])
        self.cols = self.basis.rref()[1]
        self.inverse = self.basis[:, self.cols].inv()

    def dual(self, row):
        y = Matrix([row])
        coeff = y[:, self.cols] * self.inverse
        if coeff * self.basis != y:
            return None
        return {str(k): str(x) for k, x in zip(self.keys, coeff, strict=True) if x}


def radial_constraint(words, panels, key, step):
    """Factor the corrected stationarity row as one nonzero log times a rational row."""
    c, r = key
    s, x = panels[key]
    t, y = panels[c, r + step]
    dv = sum(y[w]["V"] - x[w]["V"] for w in words)
    require(dv * step > 0, "No radial calibration")
    da = sum(y[w]["A"] - x[w]["A"] for w in words)
    ds = linear(*((1, t[w]) for w in words), *((-1, s[w]) for w in words))
    slope = linear((Q(1, dv), ds), (Q(da, dv), {2: 1}))
    rows = [linear((1, s[w]), (x[w]["A"], {2: 1}), (-x[w]["V"], slope)) for w in words]
    # Remove a constant. Every tangent is normalized. A nonempty rational
    # prime vector has nonzero log by unique factorization after clearing denominators.
    rows = [linear((1, row), (-1, rows[0])) for row in rows]
    factor = next(x for x in rows if x)
    p = min(factor)
    coefficients = [v.get(p, 0) / factor[p] for v in rows]
    require(
        all(linear((z, factor)) == v for z, v in zip(coefficients, rows, strict=True)),
        "Unfactored real constraint",
    )
    return coefficients, factor


def all_zero(words, panels, volume, keys, reference):
    """Every area is in the volume span, or stationarity fixes it."""

    def area(k):
        return [panels[k][1][w]["A"] for w in words]

    def same_entropy(k, ref=None):
        diff = [
            linear((1, panels[k][0][w]), (-1, panels[ref][0][w] if ref else {}))
            for w in words
        ]
        primes = set().union(*(x.keys() for x in diff))
        return all(volume.dual([x.get(p, 0) for x in diff]) is not None for p in primes)

    direct = {k for k in keys if volume.dual(area(k)) is not None}
    require(reference in direct, "Missing zero-area reference")
    zero, shared = [], []
    for k in sorted(set(keys) - direct):
        if same_entropy(k):
            zero.append(k)
        else:
            require(same_entropy(k, reference), "Unconstrained calibrated area")
            shared.append(k)
    return dict(
        panels=len(keys),
        area_in_volume_span=len(direct),
        zero_entropy=zero,
        same_entropy=shared,
        reference=reference,
        two_radii_outside_span=len(
            {
                c
                for c, r in keys
                if sum((c, n) in keys and (c, n) not in direct for n in (1, 2, 3)) >= 2
            }
        ),
    )


def certify(frozen):
    words, panels = report(frozen, gradients=True)
    normalized = {"sum": [1] * len(words)}
    volumes = {k: [v[w]["V"] for w in words] for k, (_, v) in panels.items()}
    span = Span(normalized | volumes)
    area = [panels[HOME, 2][1][w]["A"] for w in words]
    fixed = all_zero(words, panels, span, panels.keys(), (1597173373, 1))
    require(fixed["two_radii_outside_span"] == 0, "Possible nested area response")
    checks = {}
    for step, witnesses in WITNESSES.items():
        eligible = {
            k
            for k in panels
            if (k[0], k[1] + step) in panels
            and sum(volumes[k[0], k[1] + step]) != sum(volumes[k])
        }
        require(set(witnesses) <= eligible, "Degenerate secant")
        factors = {}
        rows = normalized.copy()
        for k in witnesses:
            rows[k], factors[str(k)] = radial_constraint(words, panels, k, step)
        restrictions = Span(rows)
        # It is enough to force the basis of all translated volume rows.
        duals = {str(k): restrictions.dual(volumes[k]) for k in span.keys if k != "sum"}
        require(None not in duals.values(), "A volume can change")
        reference = (1597173373, 1) if step == 1 else (1597173374, 3)
        checks[str(step)] = dict(
            stationary_log_factors=factors,
            volume_duals=duals,
            conclusion=all_zero(words, panels, span, eligible, reference),
        )
    return dict(
        openings=len(words),
        centers=len(panels) // 3,
        radii=[1, 2, 3],
        volume_basis=span.keys,
        central_area_dual=span.dual(area),
        fixed_masks=fixed,
        corrected=checks,
    )


def ensemble(outer):
    frozen = json.loads((HERE / "contacts.json").read_bytes())
    require(not frozen["contacts"].keys() & outer.keys(), "Changed local data")
    frozen["contacts"].update(outer)
    return frozen


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if args.record and not args.archive:
        cli.error("Recording needs both archive cuts")
    path = HERE / "outer.json"
    if args.archive:
        full = acquire(args.archive, depth=12)
        small = ensemble({})
        outer = {
            k: v for k, v in full["contacts"].items() if k not in small["contacts"]
        }
        require(ensemble(outer) == full, "Changed local survey")
    else:
        outer = json.loads(path.read_bytes())
    cert = certify(ensemble(outer))
    for target, data in ((path, outer), (HERE / "certificate.json", cert)):
        encoded = json.dumps(data, sort_keys=True, indent=2, default=str) + "\n"
        if args.record:
            with target.open("x", encoding="utf-8") as stream:
                stream.write(encoded)
        elif target.read_text() != encoded:
            raise SystemExit(f"Different {target.name}")
    print("Exact translated volume and stationarity certificates verified.")


if __name__ == "__main__":
    main()
