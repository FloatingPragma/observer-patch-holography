"""Identify exits by both notebooks, and resolve the direction of their acceleration contrast."""

from fractions import Fraction as F
from math import acos, degrees, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
RAY, M = BASE["RAY"], BASE["M"]


def survey(row, dose, chart):
    data = row["survey"]

    def kept(book):
        RAY["certify_column"](book, chart)
        return {h: book.get(h, "") for h in data["local"]}

    args = dict(
        local=data["local"],
        blank=kept(data["zero"]),
        columns={str(dose): {h: kept(v) for h, v in data["columns"].items()}},
    )
    return RAY["CAL"](args, data["members"], chart)[dose]


def triangle(ds, c, p, y, z):
    def dot(a, b):
        return (ds[y, a] + ds[y, b] - ds[a, b]) / 2

    def transverse(a, b):
        return dot(a, b) - dot(a, p) * dot(p, b) / dot(p, p)

    axis2 = transverse(c, c)
    product = transverse(c, z)
    z2 = transverse(z, z)
    normal2 = axis2 - product**2 / z2
    assert 0 < normal2 < axis2 and 0 < product
    return {
        "h": float(product) / sqrt(axis2),
        "axis": sqrt(axis2),
        "off_plane": sqrt(normal2),
        "angle": degrees(acos(sqrt(1 - normal2 / ds[c, y]))),
    }


def perturbed(ds, c, p, y, z, tolerance):
    # Each of six actual distances may vary independently in a fractional band.
    # Dot products and Schur complements use rational inclusion arithmetic.
    def add(a, b):
        return a[0] + b[0], a[1] + b[1]

    def sub(a, b):
        return a[0] - b[1], a[1] - b[0]

    def mul(a, b):
        vals = [x * y for x in a for y in b]
        return min(vals), max(vals)

    def div(a, b):
        assert b[0] > 0
        return mul(a, (1 / b[1], 1 / b[0]))

    def d(a, b):
        return tuple(ds[a, b] * (1 + i * tolerance) ** 2 for i in (-1, 1))

    def dot(a, b):
        if a == b:
            return d(y, a)
        lo, hi = sub(add(d(y, a), d(y, b)), d(a, b))
        return lo / 2, hi / 2

    def perpendicular(a, b):
        return sub(dot(a, b), div(mul(dot(p, a), dot(p, b)), d(y, p)))

    prod = perpendicular(c, z)
    c2, z2 = perpendicular(c, c), perpendicular(z, z)
    if min(c2[0], z2[0]) <= 0:
        return False, False
    norm2 = sub(c2, div(mul(prod, prod), z2))
    return prod[0] > 0, norm2[0] > 0


def check(width, sample, original, dose):
    chart = sample["roster"]
    assert all(
        chart[k] == original["roster"][k]
        for k in chart.keys() & original["roster"].keys()
    )
    c = sample["ring"][0]
    inverse_weights = {}
    for mode, rows in sample["trials"].items():
        kept = {}
        for occ, src in rows.items():
            i = int(occ)
            comparison = original["trials"][mode]["sources"][occ]
            ex = comparison["exposures"]["source mark"]
            assert (
                ex["source_word"] == src["pulse"] and src["bids"] == ex["launch_bids"]
            )
            for key, row in src["trials"].items():
                emitter, step = map(int, key.split("/"))
                raw = ex["beams"][str(emitter)]["words"]
                old = RAY["path"](emitter, raw, chart)
                source, p, y, f, o = row["survey"]["members"]
                assert source == c and [p, y] == old[-3:-1]
                assert set(chart[str(y)]["doors"]) == {p, f, o} and len({p, f, o}) == 3
                put = [f, p, o][(step + (i if mode == "ring" else 0)) % 3]
                assert RAY["path"](emitter, row["flight"], chart) == old[:-1] + [put]
                assert [len(j) - 1 for j in row["opening"]] == [2, 2 - i]
                assert row["opening"] == row["closing"] == src["bids"]
                if not step:
                    assert row["flight"] == raw
                if step < 2:
                    assert M["flight"](y, row["next_service"], chart) == [y, put]
                ds = survey(row, dose, chart)
                kept[i, emitter, step] = ds
                near = emitter == 15
                for z in (f, o):
                    metrics = triangle(ds, c, p, y, z)
                    # Even choosing the opposite holding's graduation preserves the sign.
                    sign, coplanarity = perturbed(ds, c, p, y, z, F(1, 100))
                    assert sign and coplanarity
                    if (
                        mode == "ring"
                        and i == step
                        and ((i == 0 and z == f) or (i == 1 and z == o))
                    ):
                        print(
                            width,
                            dose,
                            step,
                            "near" if near else "far",
                            f"h {metrics['h']:.6f} plane offset {metrics['off_plane']:.6f} angle {metrics['angle']:.3f}",
                        )
                        if step == 1:
                            inverse_weights[near] = (
                                metrics["h"] * float(ds[c, y]) ** 1.5 / metrics["axis"]
                            )
                            assert metrics["angle"] > (49 if near else 66)
                        else:
                            assert metrics["angle"] > (66 if near else 58)
        for (i, h, j), ds in kept.items():
            if i:
                if mode == "bypass" or j == 0:
                    assert ds == kept[0, h, j]
                elif mode == "ring":
                    assert ds != kept[0, h, j]
    ratio = inverse_weights[True] / inverse_weights[False]
    assert 1.72 < ratio < 1.77
    print(width, dose, "required near/far time-denominator ratio", f"{ratio:.6f}")


def main():
    for dose in (96, 192):
        samples = M["load"](HERE / f"books{dose}.json.gz")
        native = M["load"](
            HERE.parent / ("books.json.gz" if dose == 96 else "held.json.gz")
        )
        for width, data in samples.items():
            check(width, data, native[width], dose)
        for mode, rows in samples["14"]["trials"].items():
            wide = samples["18"]["trials"][mode]
            for occ, src in rows.items():
                assert src["pulse"] == wide[occ]["pulse"]
                for key, r in src["trials"].items():
                    other = wide[occ]["trials"][key]
                    assert r["flight"] == other["flight"] and r.get(
                        "next_service"
                    ) == other.get("next_service")
    print(
        "Both fork phases reverse the measured source contrast on both collars. Every tested tetrahedron passes the one-percent error test."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
