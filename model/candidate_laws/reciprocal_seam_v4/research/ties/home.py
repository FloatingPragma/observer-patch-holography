"""What the home journal distinguishes from a separate sharp electric comparison."""

import json

import numpy as np

from model.candidate_laws.reciprocal_seam import electric, engine
from model.candidate_laws.reciprocal_seam_v4 import source

MANIFEST = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
ENDS = (1, 3)


def run():
    path = source.RUNS / "manifest.json"
    assert source.digest(path) == MANIFEST
    manifest = json.loads(path.read_bytes())
    row = next(r for r in manifest["runs"] if r["level"] == 1)
    archive = source.RUNS / row["archive"]
    assert source.digest(archive) == row["archive_sha256"] == source.ARCHIVE
    assert (
        manifest["release"] == source.RELEASE and row["electric_summary"]["shot"] == 0
    )
    with np.load(archive, allow_pickle=False) as data:
        seed = int(data["seed"])
        assert seed == source.SEED == row["seed"] and int(data["level"]) == 1
        graph, reverse, rows = data["neighbors"], data["reverse"], data["primary_rows"]
        receipts, sharp = data["first_receipts"], data["electric"]
    ports, loads = engine.native_inputs(graph, reverse, rows)
    journal = engine.simulate(ports, loads, observer=0)
    assert journal["journal_sha256"] == row["journal_sha256"]
    home = []
    endpoint = []
    replay = []
    for a, b in zip(ENDS, reversed(ENDS), strict=True):
        (slot,) = [s for s, v in ports[a] if v == b]
        assert rows[a, 4 + slot] >> 4 == 1
        # The archived word encodes first version, home load and ingress.
        word = int(receipts[0, a])
        assert word != 65535
        version, load, ingress = word >> 4, (word >> 2) & 3, word & 3
        update = journal["observer_journal"]["versions"][version - 1]
        assert any(
            x["port_slot"] == ingress and [a, load] in x["readings"]
            for x in update["deliveries"]
        )
        home.append(
            dict(origin=a, load=load, version=version, supplier=int(graph[0, ingress]))
        )
        endpoint.append(
            dict(
                owner=a,
                settled_load=int(rows[a, 1]),
                outward_change=int(sharp[a, slot]),
            )
        )
        primary, _, _ = electric.primary_comparisons(graph, reverse, rows, observer=a)

        def change(shot):
            out = electric.sharp_readings(primary, seed, shot)
            return next(
                r["outward_flux_change"] for r in out["seams"] if r["peer"] == b
            )

        assert change(0) == int(sharp[a, slot])
        replay.append(change(1))
    assert sum(e["outward_change"] for e in endpoint) == sum(replay) == 0
    return dict(
        release=source.RELEASE,
        level=1,
        seed=seed,
        manifest_sha256=MANIFEST,
        archive_sha256=source.ARCHIVE,
        journal_sha256=journal["journal_sha256"],
        flux_change_unit="e/3",
        archived_observer_0=home,
        archived_endpoints_shot_0=endpoint,
        simulated_shot_1_outward_changes_1_3=replay,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
