"""Source-switched releases of a separately prepared stock on the complete level-one sphere.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""

import argparse
from functools import lru_cache
from hashlib import sha256
from io import BytesIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam_history.source import archived_run_bytes
from ....experiments.neutral_current.native_preparation import CANDIDATE, NativePreparation, TABLE_HASH
from ..exterior_source_probe import OBSERVATIONS

HERE = Path(__file__).resolve().parent
BASE = "level1-seed2026120113.npz"
OUTER_SHA256 = "a90b0a6d997a1832957be84ca96afca0f6112cc333c2f3d41205a05874a9987d"
PANELS = HERE / "body-panels.npz"
BALANCED_PANELS = HERE / "redistribution-panels.npz"
SUMMARY = HERE / "result.json"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def body_panel(rows, source, body, source_load, body_load, counter=None):
    """Return records at the body and its three neighbors in native gateway order."""
    n = len(rows)
    if (rows.shape != (n, n - 1 - int(counter is not None), 2, 3, 4, 48)
            or rows.dtype != np.uint8):
        raise ValueError("Body panels do not match the selected source protocol")
    addresses = (source, body, source_load, body_load) + (() if counter is None else (counter,))
    if any(isinstance(i, (bool, np.bool_)) or not isinstance(i, (int, np.integer)) for i in addresses):
        raise ValueError("Expected integer addresses and stock settings")
    if not (0 <= source < n and 0 <= body < n and source != body
            and source_load in (0, 2) and body_load in (0, 1, 2)
            and (counter is None or (0 <= counter < n and counter not in (source, body)))):
        raise ValueError("Invalid source, body or preparation")
    if counter is not None and (n != len(release_counters()) or counter != release_counters()[source]):
        raise ValueError("Wrong counter for this source")
    panel = rows[source, body - int(body > source) - int(counter is not None and body > counter),
                 source_load // 2, body_load]
    panel.setflags(write=False)
    return panel


def references():
    manifest = json.loads(archived_run_bytes("manifest.json"))
    entry, = [e for e in manifest["runs"] if e["level"] == 1]
    raw = archived_run_bytes(BASE)
    digest = sha256(raw).hexdigest()
    require(entry["archive"] == BASE and digest == entry["archive_sha256"],
            "The complete sphere differs from the release manifest")
    require(sha256(OBSERVATIONS.read_bytes()).hexdigest() == OUTER_SHA256, "The single-source controls differ")
    with np.load(BytesIO(raw), allow_pickle=False) as archive:
        base = {key: archive[key] for key in ("seed", "level", "neighbors", "reverse", "primary_rows", "first_receipts")}
    base["published_archive_sha256"] = digest
    return base


def counter_sites(base):
    """Same distant counter as the exterior release: first home at maximum recorded lag."""
    return np.argmax(base["first_receipts"] >> 4, axis=0)


@lru_cache(maxsize=1)
def release_counters():
    return tuple(counter_sites(references()))


def acquire(table, balanced=False):
    base = references()
    graph, before = base["neighbors"], base["primary_rows"]
    n = len(graph)
    counters = counter_sites(base) if balanced else [None] * n
    rows = np.empty((n, n - 1 - int(balanced), 2, 3, 4, 48), dtype=np.uint8)
    full_digest = sha256()
    sharp_digest = sha256()
    with TemporaryDirectory() as scratch, np.load(OBSERVATIONS, allow_pickle=False) as archive:
        native = NativePreparation(Path(scratch), table.resolve(), level=int(base["level"]), seed=int(base["seed"]), release="20261201-coupled-v2")
        require(np.array_equal(native.untreated, before) and np.array_equal(native.graph, graph)
                and np.array_equal(native.reverse, base["reverse"])
                and native.kernel_hash == str(archive["native_kernel_sha256"])
                and TABLE_HASH == str(archive["probability_table_sha256"]), "Different native experiment")
        outer = archive["rows"][int(balanced)]
        for s, counter in enumerate(counters):
            bodies = (p for p in range(n) if p != s and p != counter)
            for body_index, p in enumerate(bodies):
                stations = [p, *map(int, graph[p])]
                for src in (0, 2):
                    for probe in (0, 1, 2):
                        overrides = {s: (src, -1, -1, -1), p: (probe, -1, -1, -1)}
                        inputs = before[:, 0].copy()
                        inputs[[s, p]] = [src, probe]
                        if counter is not None:
                            overrides[counter] = (2 - src, -1, -1, -1)
                            inputs[counter] = 2 - src
                        arm = native.run(overrides)
                        require(np.array_equal(arm[:, 0], inputs) and np.array_equal(arm[:, 7:22], before[:, 7:22])
                                and np.all(arm[:, 47] == 1), "Source, enrollment, ballot or full coverage changed")
                        if probe == before[p, 0]:
                            require(np.array_equal(arm, outer[s, src // 2]), "Published exterior control differs")
                        rows[s, body_index, src // 2, probe] = arm[stations]
                        full_digest.update(arm.tobytes())
                        sharp_digest.update(arm[:, :7].tobytes())
    return rows, full_digest.hexdigest(), sharp_digest.hexdigest()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--tables", type=Path, required=True)
    cli.add_argument("--deposit", action="store_true")
    cli.add_argument("--balanced", action="store_true", help="swap the distant counter's load reciprocally")
    args = cli.parse_args()
    rows, digest, sharp_digest = acquire(args.tables, args.balanced)
    panels = BALANCED_PANELS if args.balanced else PANELS
    if args.deposit:
        np.savez_compressed(panels, rows=rows, full_sphere_sha256=digest, full_sharp_sha256=sharp_digest)
    else:
        with np.load(panels, allow_pickle=False) as stored:
            require(np.array_equal(rows, stored["rows"]) and digest == str(stored["full_sphere_sha256"])
                    and sharp_digest == str(stored["full_sharp_sha256"]),
                    "Native crossed preparations differ")
    print(digest)
