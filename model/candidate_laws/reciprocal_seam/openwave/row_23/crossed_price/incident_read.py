"""Reconstruct spatial scales and test both the access and the whole route."""

from hashlib import sha256
from itertools import product
import json
from math import acos, cos, sin, sqrt

from .read import HERE, require, read_clock


def digest(path):
    return sha256((HERE / path).read_bytes()).hexdigest()


def check(r):
    old = json.loads((HERE / "records.json").read_bytes())
    require(
        r["first"] == digest("records.json")
        and r["plan"] == digest("INCIDENT_PLAN.md"),
        "pinned data",
    )
    require(
        r["route"] == old["route"] and r["manifest"] == old["manifest_sha256"],
        "contact",
    )
    N = r["meter_unit"]
    _, delta = read_clock(old["clock"]["18"], old["unit"])
    scales = []
    forecast = [0.0]
    for e in r["settings"]:
        norm, curl, h, h1 = [v / N for v in e["meters"]]
        k2 = curl / norm
        require(
            abs(norm - 1) < 1e-9 and h > 0.01 and e["band"][0] < k2 < e["band"][1],
            "incident scale",
        )
        require(abs(k2 - 18 * (1 - h1 / h)) < 2e-8, "one-record scale")
        field = h * cos(256 * acos(1 - k2 / 18))
        forecast.extend((field, -field))
        scales.append(
            dict(
                k_rms=round(sqrt(k2), 9),
                access_zero=h,
                access_256=round(field, 10),
                signed_price=round(-2 * field / 9, 10),
            )
        )
    require(
        len(scales) == 3 and all(x["access_256"] > 0.01 for x in scales),
        "resolved wave",
    )
    ages = [0, 9, 10, 28, 57]
    raw = {(c, u, x, y): [i / N for i in out] for c, u, x, y, *out in r["rows"]}
    require(len(raw) == len(r["rows"]) == 175, "trials")
    prior = {v[0]: v[1:] for v in old["banks"][0]["data"]}
    result = {}
    for mode, u in product(range(7), ages):
        records = []
        for j, (x, y) in enumerate(old["dithers"]):
            row = raw[mode, u, x, y]
            E, A, *work = row
            require(abs(E - raw[0, u, x, y][0] - forecast[mode]) < 1e-9, "access wave")
            require(abs(A - (1 - 2 * E) / 18) < 1e-10, "access price")
            for m in (0, 1):
                counts = prior[u][m][j]
                W = sum(c * w for c, w in zip(counts, [-1, 5, -1], strict=True)) / (
                    18 * old["unit"]
                )
                require(abs(W - work[m]) < 1e-10, "bridge charge")
                require(abs(work[m + 2] - (W + A - 1 / 18)) < 1e-10, "complete price")
            records.append(work)
        gain = []
        for vals in zip(*records):
            _, a, b, c, d = vals
            gain.append((b + c - a - d) / (4 * sin(delta) ** 2))
        require(max(abs(gain[j] - gain[j + 2]) for j in (0, 1)) < 5e-9, "mixed price")
        g = (gain[2] + gain[3]) / 2
        require(abs(g - cos(2 * u * delta) / 16) < 5e-9, "crossing")
        result[str(u)] = round(g, 7)
        if mode % 2 == 1:
            actual = raw[mode, u, 0, 0][4] - raw[mode + 1, u, 0, 0][4]
            require(
                abs(actual + 2 * forecast[mode] / 9) < 5e-10 and abs(actual) > 0.003,
                "signed payment",
            )
    return dict(
        sha256=digest("incident.json"),
        scales=scales,
        whole_path_mixed_price_by_u=result,
        checked_contacts=len(raw),
        radiating_modes=r["component"][2] - 1,
    )


if __name__ == "__main__":
    print(
        json.dumps(check(json.loads((HERE / "incident.json").read_bytes())), indent=2)
    )
