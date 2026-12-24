"""Eliminate any common price before bounding the error in a single history."""

import json


from . import generate, surface


def comparison(data):
    plus, minus = data["positive"], data["negative"]
    a, b = plus["entropy"], minus["entropy"]
    if min(a, b) <= 0:
        return None
    delta = plus["actual"] / a - minus["actual"] / b
    error = {k: plus[k] / a**2 + minus[k] / b**2 for k in ("frob2", "gradient")}
    error["norm"] = max(plus["norm"] / a, minus["norm"] / b)
    width = surface.cap.radius(error, surface.TAU)
    return dict(delta=delta, width=width, lower=delta - width, upper=delta + width)


def run():
    report = json.loads((generate.HERE / "surface.json").read_bytes())
    cases = {}
    for key, row in report["cases"].items():
        score = surface.combine(list(row["groups"].values()))
        cases[key] = {
            name: comparison(score[name]) if score else None
            for name in surface.cap.METHODS
        }
    for name in surface.cap.METHODS:
        print(name, "missing", sum(x[name] is None for x in cases.values()))
        print(
            [
                (k, x[name])
                for k, x in cases.items()
                if x[name] and abs(x[name]["delta"]) > x[name]["width"]
            ]
        )
    return cases


if __name__ == "__main__":
    (generate.HERE / "price.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
