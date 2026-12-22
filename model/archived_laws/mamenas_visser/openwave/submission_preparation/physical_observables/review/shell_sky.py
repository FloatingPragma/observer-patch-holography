"""Check the specific signed, cold, spherical identification against the original observational tables."""

from collections import Counter, defaultdict
from hashlib import sha256
import itertools
import json
import math
from zipfile import ZipFile

import numpy as np


def assess(folder):
    with ZipFile(folder / "observations.zip") as z:
        meta = json.loads(z.read("source.json"))
        assert all(
            sha256(z.read(k)).hexdigest() == expected
            for k, expected in meta["files_sha256"].items()
        )
        t1 = z.read("table1.dat").decode().splitlines()
        t2 = z.read("table2.dat").decode().splitlines()
        copies = {}
        for catalogue, member, width in [
            (t1, "author1.mrt", 17),
            (t2, "author2.mrt", 9),
        ]:
            author = z.read(member).decode().splitlines()
            names = {t.split()[0] for t in catalogue}

            def rows(lines):
                return Counter(
                    (bits[0], tuple(float(i) for i in bits[1 : width + 1]))
                    for line in lines
                    if (bits := line.split()) and bits[0] in names
                )

            official, secondary = rows(catalogue), rows(author)
            assert official == secondary
            copies[member] = sum(official.values())
        lens = z.read("lensing.txt").decode().splitlines()
        native = json.loads(z.read("native.json"))
    cfg = json.loads((folder.parent / "tagged_volume/instrument.json").read_bytes())
    trial = json.loads((folder.parent / "tagged_volume/records.json").read_bytes())
    for s, t in zip(native["rows"], trial["stations"]):
        assert all(
            s["source"][a] == t["arms"][a]["terminal"]["source"]
            for a in ["low", "high"]
        )
    phis = []
    fields = np.array(cfg["host_vectors"])
    for a, b in zip(cfg["route"][1:], cfg["route"][2:]):
        u, v = fields[[a % 12, b % 12]]
        phis.append(
            cfg["theta"]
            * np.sqrt(
                np.dot(u + v, u + v) / 8 + np.linalg.norm(np.cross(u, v)) ** 2 / 16
            )
        )
    # Sum over the joint number k of attempts and the actual number m of active
    # turns, independently of the characteristic-function shortcut in the study.
    segments = []
    for phi in phis:
        first = []
        for active in [0.5, 15 / 32]:
            moment = 0j
            for k in range(1, 33):
                m = np.arange(k + 1)
                masses = (
                    np.array([math.comb(k, j) for j in m])
                    * active**m
                    * (1 - active) ** (k - m)
                )
                moment += 2.0 ** (-k) * np.sum(masses * np.exp(1j * m * phi))
            first.append(moment / (1 - 2.0**-32))
        segments.append([(first[0] ** k - first[1] ** k).real / 36 for k in (1, 2)])
    assert np.max(segments) <= 1e-15
    results = {}
    groups = defaultdict(list)
    for line in t2:
        cols = line.split()
        groups[cols[0]].append(list(map(float, cols[2:8])))
    assert len(groups) == 175 and sum(map(len, groups.values())) == 3391
    for line in t1:
        n = line[:11].strip()
        if sha256(n.encode()).digest()[0] & 1:
            continue

        def parse(x, y):
            return float(line[x - 1 : y])

        dist, dd, inc, di, lum, scale, hi, quality = [
            parse(x, y)
            for x, y in (
                (16, 21),
                (23, 27),
                (31, 34),
                (36, 39),
                (41, 47),
                (72, 76),
                (94, 99),
                (113, 115),
            )
        ]
        rings = sorted(groups[n])
        last = rings[-1]

        def eligible(q):
            r, v, e, gas, disk, bulge = q
            gbar = (
                (gas * abs(gas) + 0.5 * disk * abs(disk))
                * 1e6
                / (r * 3.085677581491367e19)
            )
            return scale > 0 and r >= 4 * scale and 0 < gbar <= 1.2e-11

        if (
            not eligible(last)
            or quality > 2
            or inc < 30
            or lum <= 0
            or any(j[-1] != 0 for j in rings)
        ):
            continue

        def lower(q, wide):
            _, v, e, g, d, _ = q
            gas = g * abs(g)
            disk = d * abs(d)
            if not wide:
                return max(0, v - 3 * e) ** 2 - gas - 0.5 * disk
            vmin = (
                max(0, v - 3 * e - 5)
                * math.sin(math.radians(inc))
                / math.sin(math.radians(min(90, inc + di)))
            )
            max_b = max(
                D * (u * gas + w * disk)
                for D, u, w in itertools.product(
                    (1 - dd / dist, 1 + dd / dist), (0.8, 1.2), (0.3, 0.8)
                )
            )
            return vmin**2 - max_b

        sides = [x for x in rings if eligible(x) and x[0] <= 0.8 * last[0]]
        results[n] = dict(
            nominal=lower(last, False),
            wide=lower(last, True),
            beyond_hi=0 < hi <= last[0],
            pair=([lower(sides[0], False), lower(sides[0], True)] if sides else None),
        )
    subs = {}
    for rule, subset in [
        ("outer", list(results.values())),
        ("beyond_hi", [v for v in results.values() if v["beyond_hi"]]),
        ("paired", [v for v in results.values() if v["pair"]]),
    ]:
        subs[rule] = dict(
            n=len(subset),
            nominal=sum(r["nominal"] > 0 for r in subset),
            wide=sum(r["wide"] > 0 for r in subset),
        )
        if rule == "paired":
            for j, key in enumerate(["nominal", "wide"]):
                subs[rule][key + "_both"] = sum(
                    r[key] > 0 and r["pair"][j] > 0 for r in subset
                )
    # The paper's Table 2 rounded stack average and reported statistical error,
    # rechecked here against each radius's published Table 1 velocity and weight.
    central = {
        "All": [(137.3, 11.5), (182.1, 10.8), (204.7, 8.2), (260.2, 6.2)],
        "LTG": [(137.4, 11.9), (180.1, 13.6), (200.5, 11.9), (236.1, 15.9)],
    }
    lenses = {}
    for pop in central:
        pairs = []
        for line in lens:
            if line[:24].strip() == pop and 50 < (r := float(line[25:32])) < 300:
                pairs.append(
                    [r, np.array(list(map(float, line[33:].split()))).reshape(4, 3)]
                )
        assert len(pairs) == 6
        radii = np.array([r for r, _ in pairs])
        records = np.stack([m for _, m in pairs])
        outcomes = []
        for j, (mass_upper, (avg, sem)) in enumerate(
            zip([10.5, 10.8, 11.1, 11.5], central[pop])
        ):
            vel, sig, sys = records[:, j].T
            w = sig**-2
            w /= w.sum()
            assert abs(w @ vel - avg) < 0.1
            vmax = np.sqrt(4.300917270e-6 * 10 ** (mass_upper + 0.1) / (radii - 0.005))
            epsilon = ((sig.min() + 0.005) ** 2 / (sig.min() - 0.005) ** 2 - 1) / 2
            low = avg - 2 * sem - w @ sys - 0.005 - epsilon * np.ptp(sys) - 0.15
            up = w @ vmax + epsilon * np.ptp(vmax)
            outcomes.append(
                dict(
                    outer_galaxy_floor=vel[-1] - 2 * sig[-1] - sys[-1] - 0.020,
                    outer_cold_ceiling=vmax[-1],
                    six_radius_galaxy_floor=low,
                    six_radius_cold_ceiling=up,
                )
            )
        lenses[pop] = outcomes
    return dict(
        matched_author_rows=copies,
        shell_out_and_retraced=segments,
        segments_strictly_negative=sum(x[0] < -1e-12 for x in segments),
        conditional_cold_SPARC=subs,
        conditional_cold_lensing=lenses,
    )
