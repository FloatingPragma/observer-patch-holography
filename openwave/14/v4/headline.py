"""OW-14 v4 HOLD. Offline arithmetic on supplied simulation receipts, Python 3.10+."""

import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path

DATA = Path(__file__).resolve().with_name("data")
DIGEST = {
    "marked_charge": "3b2d221d94cb8436210778797a50f6e893855337d5d81e354aaf7f02f476a0fc",
    "mobile_nine": "27dbc823ae96fbeb43d90660f6fe459914a9e7604fc8e861c25ac5e2574e3206",
    "mobile_charge": "077f7201ba158e4c37b4764e743e7f394bc83eddf55e8226f94d86a9f6c68074",
    "profile_control": "6984144e395e8df304825d9d6a878911efce552351ff0907f11bfcb60cace1c4",
    "nine_meter": "ffb2fc902f0c9353b9ad75eeee333901758d802fb70ac9a5b53b4132eb980253",
}
UNIT = 10**9
# 0.0001 e per reconstructed shell operator including rounding and calibration.
ALLOW = 100_000
LAYERS = [[6, 2], [7, 1, 5], [4, 8, 0], [3]]
CHART = {
    "holders": [
        1557806147,
        1557806144,
        1557804672,
        1557804864,
        1557804352,
        1557806464,
        1557806848,
        1557806851,
        1557806850,
        1557806862,
    ],
    "priorities": [47, 23, 21, 29, 27, 25, 4, 5, 43],
    "layers": LAYERS,
    "manifest": "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac",
    "path_sha256": "b6ea465f94a5119790e4be9c7fa0eead9ed41a9a2063a2f9fe1c46d235d6c540",
    "unit": UNIT,
}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def above(v, floor, why, allowance=ALLOW):
    """Exact positive minors after subtracting the bound and its error budget."""
    a, b, x, y = v
    f = floor + allowance
    require(
        all(type(i) is int for i in v)
        and a > f
        and 4 * (a - f) * (b - f) > (2 * x - a - b) ** 2 + (2 * y - a - b) ** 2,
        why,
    )


def below(v, ceiling, why):
    above([-z for z in v], -ceiling, why)


def combine(rows):
    return [sum(col) for col in zip(*rows, strict=True)]


def uniform(doc, name):
    """At each fixed vacancy, each occupied rank has mean 0 or 1/3 in thirds."""
    n = doc[name]
    require(
        n["dimension"] == (6300 if name == "N" else 4200)
        and n["denominator_per_vacancy"] == 1260
        and n["layout_per_vacancy"] == 405
        and n["tag_per_vacancy"] == 81,
        "uniform population",
    )
    for vacancy, row in zip(range(10), n["panels"], strict=True):
        seats = [k for k in range(10) if k != vacancy]
        radii = [abs(k - seats[4]) for k in seats]
        counts = [radii.count(k) * int(name == "P") for k in range(6)]
        require(
            row["vacancy"] == vacancy
            and row["centre"] == seats[4]
            and row["all_thirds"] == [420 * c for c in counts]
            and row["tag_thirds"] == [27 * c for c in counts],
            "uniform profile",
        )


def profile(name, panels, readings):
    """Check both cycles, then reconcile the four centre-resolved reports."""
    require(len(readings) == 8 and len(panels) == 4, "four offsets twice")
    for row in readings:
        shells = row["shells"]
        require(len(shells) == 6, "all six radii")
        above(shells[0], 81_000_000, "positive centre")
        if name == "N":
            below(shells[2], -291_000_000, "neutral intermediate shell")
            below(shells[3], -15_000_000, "neutral third shell")
            above(shells[4], 146_000_000, "positive rim at four")
            above(shells[5], 135_000_000, "positive rim at five")
            moment = [
                sum(k * k * v for k, v in enumerate(col))
                for col in zip(*shells, strict=True)
            ]
            above(moment, 3_280_000_000, "signed second moment", 55 * ALLOW)
            wide = combine(shells[:2])
            require(
                wide[0] < -19_000_000 - 2 * ALLOW and wide[1] > 156_000_000 + 2 * ALLOW,
                "one-link core changes sign between lines",
            )
        else:
            above(shells[2], -30_000_000, "positive preparation shell bound")
        require(
            all(abs(t - UNIT * (name == "P")) <= 3 for t in combine(shells)),
            "total charge including rim",
        )
    for row, panel in zip(readings[:4], panels, strict=True):
        for j, label in [(0, "core"), (2, "shell")]:
            scored = combine([panel[f"{side}_{label}"] for side in ("left", "right")])
            require(
                max(abs(x - y) for x, y in zip(scored, row["shells"][j], strict=True))
                <= 1,
                "centres must reconstruct unconditional profile",
            )
        # Give all misses score zero. Preserve the independent layout control.
        for side in ("left", "right"):
            tag, layout = panel[f"{side}_tag"], panel[f"{side}_layout"]
            require(
                all(0 <= t <= b <= UNIT for t, b in zip(tag, layout, strict=True)),
                "tag rate",
            )
            above(
                [2 * t - b for t, b in zip(tag, layout, strict=True)],
                122_000_000 if name == "N" else 60_000_000,
                "tag excess over half the layout",
                400_000,
            )
            if name == "N":
                above(panel[f"{side}_tag_core"], 13_000_000, "tagged centre")
                below(panel[f"{side}_tag_shell"], -9_000_000, "tagged shell")


def cost(square, odd, k):
    require(len(square) == 9 and len(odd) == k, "matching width")
    require(
        all(type(x) is int and 0 <= x <= 36 * UNIT for x in square), "electric square"
    )
    require(all(type(x) is int and 0 <= x <= UNIT for x in odd), "odd frequency")
    return (sum(square) / 108 + pi / 2 * sum(odd)) / UNIT


def duration(charged, held):
    require(held["active"] == [[6, 2], [7, 1, 5], [4, 0], [3]], "held calendar")
    require(charged["external_P"] == round(UNIT / 3), "held compensator field")
    mobile, parked = {}, {}
    for name in ("N", "P"):
        # Use the two individual lines, without treating short-delay coherences as stationary.
        prices = []
        for i in range(2):
            visits = [
                cost(
                    [v[i] for v in row["square"]],
                    [v[i] for v in row["odd"]],
                    len(LAYERS[t % 4]),
                )
                for t, row in enumerate(charged[name])
            ]
            p = sum(visits[:4])
            require(
                max(abs(sum(visits[t : t + 4]) - p) for t in range(5)) < 1e-7,
                "stationary line",
            )
            if name == "P":
                require(
                    abs(p - charged["prices"][i] / UNIT) < 1e-7, "P price calibration"
                )
            prices.append(p)
        mobile[name] = prices
        parked[name] = sum(
            cost(row["square"], row["odd"], len(links))
            for row, links in zip(held[name]["stops"], held["active"], strict=True)
        )
        require(
            abs(parked[name] - held[name]["duration"][0] / UNIT) < 1e-7,
            "held price calibration",
        )
    require(min(mobile["P"]) - max(mobile["N"]) > 0.055 + 2e-4, "mobile ordering")
    require(parked["N"] - parked["P"] > 0.189 + 2e-4, "opposite held ordering")
    return {
        "mobile_N": [round(z, 6) for z in mobile["N"]],
        "mobile_P_without_left_cut": [round(z, 6) for z in mobile["P"]],
        "mobile_P_with_left_cut": [round(z + 1 / 3, 6) for z in mobile["P"]],
        "held_nine_N_minus_P": round(parked["N"] - parked["P"], 6),
    }


def marked(doc, name, native):
    require(doc["reference_sha256"] == DIGEST["mobile_charge"], "marked input")
    rows = doc[name]["records"]
    require([r["count"] for r in rows] == [0, 1, 4, 40, 400], "marked clock")
    for k in (0, 1):
        require(rows[k]["shells"] == native[k]["shells"], "identical first visit")
    if name == "N":
        below(rows[2]["shells"][0], 54_000_000, "marked centre")
        below(rows[3]["shells"][0], -500_000, "marked reversal")
        above(rows[3]["shells"][2], -3_300_000, "marked shell")
    else:
        above(rows[3]["shells"][2], 194_000_000, "marked positive shell")


def replay(docs):
    for doc in docs.values():
        require(
            all(doc[k] == v for k, v in CHART.items()), "common guide, counts and units"
        )
    p = docs["mobile_charge"]
    require(
        p["companion"] == docs["profile_control"]["companion"] == 1557806145
        and p["parked_priority"] == 45,
        "companion",
    )
    for name, src in (("N", docs["mobile_nine"]), ("P", p)):
        profile(name, src["panels"], p[name])
        uniform(docs["profile_control"], name)
        marked(docs["marked_charge"], name, p[name])
    return {
        "scope": "OW-14 v4 HOLD. Conditional receipt replay on supplied mobile preparations.",
        "full_replay_required": "RER tests mobile_nine, mobile_charge, profile_control, marked_charge and nine_meter for propagation, mode selection, calibration and spectral bounds.",
        "counts_checked_per_preparation": 8,
        "charge_bounds_e": {
            "N_and_P_centre_above": 0.081,
            "N_two_links_below": -0.291,
            "P_two_links_above": -0.030,
            "N_three_links_below": -0.015,
            "N_four_links_above": 0.146,
            "N_five_links_above": 0.135,
            "N_uniform_all_radii": 0,
            "N_marked_centre_at_40_below": -0.0005,
        },
        "N_signed_second_moment_above_e_link_squared": 3.28,
        "radians_per_four_counts": duration(p, docs["nine_meter"]),
        "physical_neutron_mass_order_established": False,
        "negative_outer_rim_established": False,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--input", type=Path, default=DATA, help="directory of five receipts"
    )
    directory = parser.parse_args().input
    raw = {k: (directory / f"{k}.json").read_bytes() for k in DIGEST}
    result = replay({k: json.loads(blob) for k, blob in raw.items()})
    for k, blob in raw.items():
        require(sha256(blob).hexdigest() == DIGEST[k], f"{k} digest")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
