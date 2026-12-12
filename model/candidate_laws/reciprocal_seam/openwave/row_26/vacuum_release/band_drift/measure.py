"""L4 weak exchange with the static phase, recurrence limit and cold band."""

import argparse
from hashlib import sha256
import json
from math import factorial
from pathlib import Path

import networkx as nx
import numpy as np

from ....receipts import matches
from ..sphere import SEED, Survey, Vacuum
from ..boundary import HEIGHT
from . import band, source, static
from .smooth import smooth

HERE = Path(__file__).resolve().parent
# Face, launch receiver, depth, compact envelope radius in face spacings.
POSITIONS = (
    (9, 57, 4, 2.25),
    (43, 53, 6, 2.25),
    (21, 228, 8, 2.25),
    (43, 53, 6, 3.75),
    (21, 228, 8, 3.75),
    (21, 228, 8, 5.25),
)


def projection(s, K, omega, ruler):
    # A zero vector of the positive 9-lambda form assigns opposite
    # faces of each owner edge equal values.
    pairs = nx.Graph()
    for a, b in s.full.seams:
        (x,) = s.faces[a] - s.faces[b]
        (y,) = s.faces[b] - s.faces[a]
        pairs.add_edge(x, y)
    assert nx.is_connected(pairs) and len(pairs) == s.full.faces
    assert max(K) < 0.18 and min(K) > 0
    assert max(omega) < 3 * np.sin(np.pi / 3)
    delta2 = (1.5**2) * (0.18 * 9 / 36) ** 7 / factorial(7)
    return dict(
        connected_faces=len(pairs),
        cost_min=min(K),
        cost_max=max(K),
        omega_min=min(omega),
        omega_max=max(omega),
        maximal_squared_coupling=delta2,
        max_shift_bias_2=2 * max(ruler) * 4 * delta2,
    )


def clean(obj):
    if isinstance(obj, dict):
        return {k: clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [clean(v) for v in obj]
    if isinstance(obj, (float, np.floating)):
        return 0.0 if abs(obj) < 1e-15 else float(f"{obj:.10g}")
    return obj


def measure():
    s = Survey(4)
    manifest = (HERE.parents[3] / "runs/manifest.json").read_bytes()
    info = json.loads(manifest)
    assert info["release"] == "20261203-electric-seams-v1"
    run = next(z for z in info["runs"] if z["level"] == s.level and z["seed"] == SEED)
    vac = Vacuum(s.full)
    K, omega = band.costs(vac)
    pos, ruler = band.develop(s)
    contact = static.receiver(s, vac, omega)
    bound = projection(s, K, omega, ruler)
    hops = nx.multi_source_dijkstra_path_length(vac.graph, static.BALANCE)
    readers = []
    H = {q: band.exchange(s, K, q) for q in (1, -3, 0)}
    for f, observer, n, width in POSITIONS:
        assert s.tri[f] == (0, n) and f in s.faces[observer]
        R = n * HEIGHT
        distance = min(
            hops[j]
            for x, h in ((0, 0), (-0.5, -1), (0.5, -1), (-0.5, 1), (0.5, 1))
            for j in np.flatnonzero(band.cold(pos, x, R + h * HEIGHT, width))
        )
        assert distance > 60
        bank = {str(q): band.sample(h, pos, ruler, R, width) for q, h in H.items()}
        for q, v in bank.items():
            if q == "0":
                assert abs(v["inward"]) < 1e-13
            else:
                assert v["inward"] > 0 and min(v["shifts"]) > 0
        prepared = {}
        for name, q, load in band.TAGS:
            v = bank[str(q)]
            rest = 1.5 + 24 * load**2 - v["gain"]
            prepared[name] = dict(
                phase=rest,
                log_phase_gradient=v["energy_slope"] / rest,
                log_gap_gradient=-v["energy_slope"] / v["gain"],
                recoil_phase_product=rest * v["radial_mobility"],
            )
        readers.append(
            dict(
                face=f,
                observer=observer,
                radius=R,
                width=width,
                parked_distance=distance,
                signals=bank,
                clocks=prepared,
            )
        )
    return clean(
        dict(
            release=info["release"],
            seed=SEED,
            level=4,
            poles=list(s.poles),
            manifest_sha256=sha256(manifest).hexdigest(),
            archive_sha256=run["archive_sha256"],
            ordinary=static.audit(s),
            contact=contact,
            projection=bound,
            times=[0.25, 1.0, 2.0],
            packets=readers,
            control=[source.compare(s, pos, ruler, wall) for wall in (20, 32)],
            smooth=smooth(),
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable finite checks.")
    result = measure()
    if args.verify:
        assert matches(HERE / "readings.json", result)
        print("Verified static suppression, cold clocks, recoil and drift.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
