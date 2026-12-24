"""Test all physically possible coverage settings in each enrolled SPARC ring."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from cosmology.rar_deep_regime.finite_halo import tracer_shapes as survey
from . import law


HERE = Path(__file__).resolve().parent
BOUNDS = {
    "independent": (law.source_multiplier(Q(0)), law.source_multiplier(Q(1))),
    "arbitrary_visits": (Q(3, 2), Q(13, 8)),
}


def constraints(rings, geometry, extra, bounds, model="ordinary"):
    rows = survey.constraints(rings, model, 5, extra, geometry, Q(1))
    for ring in rings:
        for sign, factor in zip(("upper", "lower"), bounds, strict=True):
            key = f"{ring.line}/{sign}"
            vector, rhs = rows[key]
            rows[key] = ([factor * x for x in vector], rhs)
    return rows


def compare(galaxies, geometry, multipliers, archived, write):
    results = {}
    exclusions = Counter()
    nominal = Counter()
    for name, rings in galaxies.items():
        passing = {}
        for n in (2, 5):
            good = []
            for ring in rings:
                gas, disk, bulge = ring.template
                base = gas + disk / 2 + Q(7, 10) * bulge
                bounds = (
                    max(0, ring.speed - n * ring.error) ** 2,
                    (ring.speed + n * ring.error) ** 2,
                )
                if (
                    multipliers[0] * base <= bounds[1]
                    and multipliers[1] * base >= bounds[0]
                ):
                    good.append(ring.line)
            passing[str(n)] = good
            nominal[f"rings_{n}"] += len(good)
            nominal[f"galaxies_{n}"] += len(good) == len(rings)
        cases = {}
        for extra in (0, 10):
            rows = constraints(rings, geometry[name], extra, multipliers)
            cert = (
                survey.discover(rows)
                if write
                else archived["galaxies"][name]["envelope"][str(extra)]
            )
            status = survey.validate(rows, cert)
            exclusions[str(extra)] += status == "excluded"
            cases[str(extra)] = cert
        results[name] = {
            "rings": [r.line for r in rings],
            "nominal": passing,
            "envelope": cases,
        }
    return dict(
        multipliers=list(map(str, multipliers)),
        counts=dict(
            galaxies=len(galaxies),
            rings=sum(map(len, galaxies.values())),
            nominal=dict(nominal),
            excluded=dict(exclusions),
        ),
        galaxies=results,
    )


def arbitrary_mass(galaxies, geometry, archived, write):
    # For an arbitrary coincidence mass m, the largest radial ratio is
    # (1+5m/8)/(1+m/2) <= 5/4. Give each tracer a free scale as well.
    cap = Q(5, 4)
    cases = {}
    excluded = Counter()
    for name, rings in galaxies.items():
        cases[name] = {}
        for extra in (0, 10):
            rows = constraints(
                rings, geometry[name], extra, (Q(1), cap), "free_tracers"
            )
            cert = (
                survey.discover(rows)
                if write
                else archived["galaxies"][name][str(extra)]
            )
            excluded[str(extra)] += survey.validate(rows, cert) == "excluded"
            cases[name][str(extra)] = cert

    witness = {r.line: r for r in galaxies["NGC1003"]}
    inner, outer = witness[642], witness[656]
    assert (inner.radius, outer.radius) == (Q("14.49"), Q("26.08"))
    assert all(
        i > 0 or i == o == 0
        for i, o in zip(inner.template, outer.template, strict=True)
    )
    tracer_ratio = max(
        o / i for i, o in zip(inner.template, outer.template, strict=True) if i > 0
    )
    residuals = {}
    for extra in (0, 10):
        inner_max = (inner.speed + 5 * inner.error + extra) ** 2
        outer_min = max(0, outer.speed - 5 * outer.error - extra) ** 2
        residuals[str(extra)] = str(
            max(0, 1 - cap * tracer_ratio * inner_max / outer_min)
        )
    return dict(
        radial_multiplier_cap=str(cap),
        excluded=dict(excluded),
        galaxies=cases,
        NGC1003=dict(
            inner_line=inner.line,
            outer_line=outer.line,
            max_tracer_ratio=str(tracer_ratio),
            missing_outer_fraction=residuals,
        ),
    )


def run(write):
    dest = HERE / "galaxies.json"
    archived = {} if write else json.loads(dest.read_text())
    galaxies, geometry = survey.read_catalogue()
    data = dict(
        models={
            name: compare(
                galaxies,
                geometry,
                bounds,
                archived.get("models", {}).get(name, {}),
                write,
            )
            for name, bounds in BOUNDS.items()
        },
        free_mass=arbitrary_mass(
            galaxies, geometry, archived.get("free_mass", {}), write
        ),
        table_sha256={
            f: sha256(survey.INPUTS[f].read_bytes()).hexdigest()
            for f in ("table1.dat", "table2.dat")
        },
    )
    if write:
        dest.write_text(json.dumps(data, indent=1) + "\n")
    else:
        assert json.loads(dest.read_text()) == data
    print(json.dumps({name: part["counts"] for name, part in data["models"].items()}))
    print(json.dumps({k: v for k, v in data["free_mass"].items() if k != "galaxies"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    run(parser.parse_args().write)
