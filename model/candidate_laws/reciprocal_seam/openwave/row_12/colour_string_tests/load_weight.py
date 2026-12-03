"""Couple the row-02 sharp-load weight to each booked swap in the winding chamber."""

import argparse
import json
from pathlib import Path

from ....thermal_probes.work.work_probe import INITIAL_WEIGHT, instrument, trial, unload
from .separation_work import ARCHIVE, HERE, REGISTRY, digest, geometry, move, require


def energy_at(adj, stock, sites):
    # The registered instrument needs the current loads and enrolled neighbors.
    # Our held chamber has its own declared primitive contacts. There is no
    # historical service depth in this read. Only current loads enter the weight.
    def chamber_history(site):
        load = int(stock[site] != 0)
        incident = [(None, peer, None, None, None) for peer in adj[site]]
        return load, load, incident

    return instrument(chamber_history, sites)


def run(archive):
    enrolled = (HERE / "separation-work.json").read_bytes()
    readings = json.loads(enrolled)
    _, edges, adj, path, _, _, booked, _ = geometry(archive)
    require(readings["native_manifest_sha256"] == REGISTRY, "Wrong source")
    home, donor = booked
    models = ("site", "bond")

    # The positive calibration has two sharp loads (not two stock labels).
    def isolated_history(site):
        return (0, 2)[site], (0, 2)[site], [(None, 1 - site, None, None, None)]

    standard = instrument(isolated_history, (0, 1))
    calibration = {m: trial((0, 2), ("repair",), standard, m) for m in models}
    require(
        [calibration[m]["weight_half_units"][-1] for m in models] == [4, 3],
        "Sharp positive calibration failed",
    )
    require(
        [calibration[m]["secondary_load_excited"] for m in models] == [1, 0],
        "Secondary load read failed",
    )
    profiles = {}
    for arm, records in readings["profiles"].items():
        stock = [0] * 36
        stock[path[0]] = stock[donor] = 1
        stock[home] = 4
        if arm in ("singlet", "octet"):
            stock[readings["fixed_colour_sites_conjugate"][1]] = 1
            stock[readings["fixed_lower_site_conjugate"]] = 5
        flux = [0] * len(edges)
        opening = stock[:]
        rung = dict.fromkeys(models, INITIAL_WEIGHT)
        log = []

        def stroke(a, b):
            energy = energy_at(adj, stock, [a, b])
            q = tuple(int(stock[s] != 0) for s in (a, b))
            move(stock, edges, flux, a, b)
            for model in models:
                result = trial(q, ("swap",), energy, model, initial=rung[model])
                require(
                    result["final_loads"] == tuple(int(stock[s] != 0) for s in (a, b)),
                    "Weight blocked the stock or changed its destination",
                )
                rung[model] = result["weight_half_units"][-1]
            log.append(dict(moving_sites=[a, b], rungs=rung.copy()))

        stroke(home, donor)
        staging = list(zip(path[1 : path.index(home)], path[2 : path.index(home) + 1]))
        for a, b in reversed(staging):
            stroke(b, a)
        for i, record in enumerate(records):
            if i:
                stroke(records[i - 1]["moving_site"], record["moving_site"])
            require(
                stock[record["moving_site"]] == 1
                and flux == record["charge_change_thirds_by_edge"],
                "Independent route lost the delivered colour or electric ledger",
            )
        for a, b in staging:
            stroke(a, b)
        stroke(home, donor)
        require(
            stock == opening and not any(flux),
            "Inverse lost a stock or electric record",
        )
        require(
            all(stroke["rungs"] == dict.fromkeys(models, 2) for stroke in log),
            "Unexpected sharp-load price",
        )
        profiles[arm] = dict(
            swaps=log,
            final_rung=rung,
            secondary_loads={m: unload(rung[m], 0, INITIAL_WEIGHT)[1] for m in models},
        )
    return dict(
        run=readings["run"],
        release=readings["release"],
        native_manifest_sha256=REGISTRY,
        separation_receipt_sha256=digest(enrolled),
        instrument="thermal_probes/work/work_probe.py, instrument and trial. Run two independent sharp-load weights from rung 2 in the same commissioned 92-contact chamber.",
        standards=calibration,
        routes=profiles,
        finding="A full swap permutes site loads. Each sector contains only single and vacant ports, so no (0,2) bond ever contributes. Both weights remain at rung 2 on every move, while an isolated (0,2) to (1,1) calibration raises them to 4 and 3.",
        scope="This calibrated reversible weight responds to sharp site or complementary-bond load, which is identical across the colour comparisons. It does not measure total colour, field or controller work.",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=ARCHIVE)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    value = json.dumps(run(args.archive), indent=2) + "\n"
    file = HERE / "load-weight.json"
    if args.verify:
        require(file.read_text() == value, "Weight receipt differs")
    else:
        file.write_text(value)
