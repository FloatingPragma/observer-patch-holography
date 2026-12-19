"""Retrospective calibration check conditional on the observed positive count."""

from decimal import Decimal as D, localcontext
import json
from pathlib import Path

HERE = Path(__file__).parent


def count_law(ps):
    mass = [D(1)]
    for p in ps:
        mass.append(D(0))
        for j in range(len(mass) - 1, 0, -1):
            mass[j] += p * (mass[j - 1] - mass[j])
        mass[0] *= 1 - p
    return mass


def method(rows, name):
    labels = [row["sign"] == 1 for row in rows]
    ps = [D.from_float(row[name]) for row in rows]
    n = sum(labels)
    mass = count_law(ps)
    assert abs(sum(mass) - 1) < D("1e-38")
    ll = sum((p if plus else 1 - p).ln() for p, plus in zip(ps, labels, strict=True))
    return {
        "expected": sum(ps),
        "two_sided": min(D(1), 2 * sum(mass[: n + 1]), 2 * sum(mass[n:])),
        "log_mass": mass[n].ln(),
        "log_likelihood": ll,
        "conditional": ll - mass[n].ln(),
    }


def inspect(rows):
    with localcontext() as ctx:
        ctx.prec = 50
        values = {key: method(rows, key) for key in ("p", "dephase", "reset", "fair")}
        return dict(
            n=len(rows),
            plus=sum(row["sign"] == 1 for row in rows),
            models={
                k: {m: float(v) for m, v in rec.items()} for k, rec in values.items()
            },
            conditional_advantage={
                k: float(values["p"]["conditional"] - values[k]["conditional"])
                for k in values
                if k != "p"
            },
        )


def run():
    out = {}
    for panel in ("prefix", "phase"):
        data = json.loads((HERE / (panel + ".json")).read_bytes())
        assert data["passed"] and not data["shared_link_diagnostic"]
        for key, v in data["cases"].items():
            out[key] = inspect([r for r in v["releases"] if r["moves"] >= 2])
    return out


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
