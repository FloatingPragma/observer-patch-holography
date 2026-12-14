"""Conditional static mass ceilings from central receipt dates, one origin at a time."""

from fractions import Fraction as F
from hashlib import sha256
import json
from operator import index
from pathlib import Path

import numpy as np

OUT = Path(__file__).with_suffix(".json")
HERE = OUT.parent.parent
PIN = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
INDEX = "f03216855d00dced0e2d637e95d991e4eb291bc70132589d116fdcbc8f301eef"
PANEL = "a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18"


def bound(D, horizon=13952):
    """Open ceilings for the static reconstruction in catalogue_clock.md only."""
    if D is None:
        return None
    D, horizon = index(D), index(horizon)
    if not 4 <= D < horizon:
        return None
    j = horizon - D
    u = 1 + F(1, j)
    d = F(D - 1 + min(j, D - 1), 2)
    if d <= u:
        return None
    ceiling = (u**2 - 1) / (1 - u / d)
    return dict(
        J=j,
        lapse_upper=u,
        optical_distance_lower=d,
        compactness_upper=min(F(1), ceiling),
        mass_length_upper=min(u, ceiling) / 2,
    )


def checked(path, pin):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != pin:
        raise ValueError(f"Unexpected receipt {path.name}")
    return raw


def records():
    source = HERE / "slice202/receipts/level202-r13952"
    manifest = json.loads(checked(source / "manifest.json", PIN))
    pins = manifest["files"]
    key = "level202-r13952/level202-central.json"
    receipt = json.loads(checked(source / "level202-central.json", pins[key]["sha256"]))
    peer = json.loads(checked(HERE / "slice202/ranges.json", PANEL))
    book = HERE / "rest_reference"
    meta = json.loads(checked(book / "energy_index.json", INDEX))
    arrival = json.loads(
        checked(book / "arrivals.json", meta["files"]["arrivals.json"])
    )
    assert PIN == meta["manifest_sha256"] == arrival["manifest_sha256"]
    assert receipt["first_halo_version"] == 13953
    assert receipt["last_exact_version"] == arrival["last_productive"] == 13952
    assert arrival["receiver"] == peer["offsets"][0] == 1597151118
    assert (
        receipt["journal_file_sha256"]
        == arrival["journal_sha256"]
        == peer["central"]["journal_file_sha256"]
    )
    raw = checked(book / "energy_index.bin", meta["sha256"])
    groups = {}
    for k in range(6):
        name = f"release/{k}"
        g = meta["groups"][name]
        groups[name] = np.frombuffer(
            raw, "<i4", offset=g["byte_offset"], count=g["count"] * 8
        ).reshape(-1, 8)
    digest = sha256(b"".join(g[:, 5:].tobytes() for g in groups.values())).hexdigest()
    assert digest == arrival["binary_sha256"]
    return receipt, peer, groups


def run():
    receipt, peer, groups = records()
    horizon = receipt["last_exact_version"]
    dates = np.concatenate([g[:, 5] for g in groups.values()]) // 16
    assert np.all((dates == -1) | ((dates >= 29) & (dates <= horizon)))
    counts = np.bincount(dates[dates >= 0])
    limits = {d: bound(d, horizon) for d in range(4, horizon) if counts[d]}
    best = min(limits, key=lambda d: limits[d]["mass_length_upper"])
    examples = []
    on_panel = []
    for name, group in groups.items():
        hit = np.isin(group[:, [0, 3, 4]], peer["offsets"]).any(axis=1)
        for i in np.flatnonzero(hit):
            on_panel.append((name, int(i) + 1))
        for i in np.flatnonzero(
            hit | (group[:, 5] // 16 == best) | (group[:, 0] == 1442341204)
        ):
            a, _, _, h, third, *tags = map(int, group[i])
            ticks = [tag // 16 for tag in tags]
            if hit[i]:
                assert [a, h, third] == peer["offsets"][4:]
                assert ticks == peer["direct_records"][0][4:]
            test = limits[ticks[0]]
            examples.append(
                dict(
                    group=name,
                    entry=int(i) + 1,
                    owners=[a, h, third],
                    arrivals=ticks,
                    J=test["J"],
                    open_bounds={k: str(v) for k, v in test.items() if k != "J"},
                )
            )
    assert on_panel == [("release/2", 18373)]
    return dict(
        release=receipt["release"],
        seed=receipt["base_seed"],
        manifest_sha256=PIN,
        journal_sha256=receipt["journal_file_sha256"],
        index_sha256=INDEX,
        seven_history_panel_sha256=PANEL,
        observer_0=peer["offsets"][0],
        horizon=horizon,
        issuers=len(dates),
        unheard=int((dates < 0).sum()),
        last_only=int(counts[horizon]),
        conditional=sum(int(counts[d]) for d in limits),
        conditional_below_central_light_ticks={
            key: sum(
                int(counts[d])
                for d, v in limits.items()
                if v["mass_length_upper"] <= F(key)
            )
            for key in ("0.0001", "0.001", "0.01", "0.1")
        },
        examples=examples,
        panel_four_events=sum(peer["productive_ticks"][i] + 1 for i in (0, 4, 5, 6)),
        scope="Separate hypothetical static central sources at issuers, one neighbour at or outside the rim. Total mass length only. No identification with a later release.",
        measured_mass=None,
        rest_energy=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
