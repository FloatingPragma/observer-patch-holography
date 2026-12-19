"""Compare the archived terminal predictions with simultaneous detector limits."""

import json
from .journal import HERE, PIN, digest


def run():
    paths = [HERE / "result.json"] + [
        HERE.parent / "twins" / f"{name}.json" for name in ("results", "split")
    ]
    new, old, split = [json.loads(p.read_bytes()) for p in paths]
    assert old["manifest"] == split["manifest"] == PIN
    assert old["cases"].keys() == split["cases"].keys() == new["cases"].keys()
    methods = ("law", "reader", "shift")
    outside = {m: [] for m in methods}
    for name, row in new["cases"].items():
        prior = old["cases"][name]
        assert row["more"] == prior["contrast"]["more"]
        for side in ("a", "b"):
            assert row[side]["moves"] == prior[side]["moves"]
            pred = split["cases"][name][side]["estimates"]
            for m in methods:
                for k, term in (("K", "other"), ("V", "potential")):
                    lo, hi = row[side][k]
                    x = pred[m][term]
                    if x < lo or (hi is not None and x > hi):
                        outside[m].append(
                            dict(
                                arm=f"{name}/{side}",
                                reading=k,
                                interval=[lo, hi],
                                prediction=x,
                            )
                        )
    return dict(
        inputs={p.name: digest(p) for p in paths},
        per_method=4 * len(new["cases"]),
        outside=outside,
    )


if __name__ == "__main__":
    result = run()
    (HERE / "forecast.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["outside"])
