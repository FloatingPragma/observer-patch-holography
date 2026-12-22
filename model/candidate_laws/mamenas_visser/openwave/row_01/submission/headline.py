"""Offline read of the complete three-booking records and calibrated final meters."""

import gzip
import hashlib
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent


def outcomes(rows, column, draws=False):
    values = {}
    for word, weight, linear, circular, impulse, other, yes, no in rows:
        key = word, impulse, other
        if column is None:
            values[key] = yes + no if draws else weight
        else:
            p = (linear, circular)[column]
            if draws and column != 1:
                raise ValueError("the sampled terminal reference was circular")
            values[key + (1,)] = yes if draws else p
            values[key + (0,)] = no if draws else weight - p
    return values


def main():
    data = json.loads((HERE / "inputs.json").read_bytes())
    raw = gzip.decompress((HERE / "words.json.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == data["raw_uncompressed_sha256"]
    banks = json.loads(raw)
    summaries = []
    for lab in data["labs"]:
        assert lab["winding"] == [1, -1]
        for setting, panel in lab["results"].items():
            first, second = [
                banks[f"{lab['seed']}/{setting}/{sign}"]
                for sign in ("positive", "conjugate")
            ]
            regional = {}
            for _, probability, _, _, here, other, _, _ in first:
                name = f"{here},{other}"
                regional[name] = regional.get(name, 0.0) + probability
            assert regional.keys() == panel["positive_impulses"].keys()
            assert all(
                abs(v - panel["positive_impulses"][k]) < 1e-8
                for k, v in regional.items()
            )
            if setting == "0/1":
                assert set(regional) == {"2,0", "0,2"} and 0.29 < regional["2,0"] < 0.31
            else:
                assert set(regional) == {"0,0"}
            contrasts = {}
            for mode, column in (
                ("record", None),
                ("with_linear", 0),
                ("with_circular", 1),
            ):
                a, b = [outcomes(rows, column) for rows in (first, second)]
                keys = a.keys() | b.keys()
                assert (
                    abs(sum(a.values()) - 1) < 1e-8 and abs(sum(b.values()) - 1) < 1e-8
                )
                tv = sum(abs(a.get(k, 0) - b.get(k, 0)) for k in keys) / 2
                assert abs(tv - panel["TV"][mode]) < 1e-8
                contrasts[mode] = round(tv, 9)
                if column != 0:
                    ac, bc = [outcomes(rows, column, True) for rows in (first, second)]
                    shots = data["shots_per_arm"]
                    assert sum(ac.values()) == sum(bc.values()) == shots
                    chosen = {k for k in keys if a.get(k, 0) > b.get(k, 0) + 1e-10}
                    difference = (
                        sum(ac.get(k, 0) - bc.get(k, 0) for k in chosen) / shots
                    )
                    pred = sum(a.get(k, 0) - b.get(k, 0) for k in chosen)
                    radius = math.sqrt(2 * math.log(2 * 32 / 0.01) / shots)
                    assert abs(difference - pred) <= radius
            if setting.startswith("0/"):
                assert contrasts["record"] == contrasts["with_linear"] == 0
            else:
                assert contrasts["record"] > 0.01
            if setting == "0/0":
                assert 0.31 < contrasts["with_circular"] < 0.32
            summaries.append([lab["seed"], setting, contrasts])
    print(json.dumps(summaries, ensure_ascii=False))


if __name__ == "__main__":
    main()
