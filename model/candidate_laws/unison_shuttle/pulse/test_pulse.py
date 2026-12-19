"""Independent audit. Stream keys verify the apparatus only, never the test direction."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pytest
from scipy.sparse.csgraph import shortest_path

from ...unison_loom import reader
from .. import records
from . import read

HERE = Path(__file__).parent
OLD = HERE.parent / "relay" / "sample"
NEW = HERE / "sample"
TAGS = {"a": 9721, "b": 9722, "sham": 9723}


def load(root, file):
    return json.loads((root / file).read_bytes())


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def test_manifest():
    assert (
        digest(NEW / "manifest.json")
        == "5fb6f12b0cdd4ddcb0edac0cfd4b1a032c4508890222db85770f739278d769fb"
    )
    assert (
        digest(OLD / "manifest.json")
        == "2670f006ac0111930e94a05b2dfe36566d5eae247438df92d95d6640d3c7b571"
    )
    pilot, fresh = [load(root, "manifest.json") for root in (OLD, NEW)]
    assert fresh["pulse_plan"] == digest(HERE / "PLAN.md")
    assert fresh["fresh_meters"] == TAGS
    for k in ("collider", "kernel_sha256", "interventions", "plan", "relay_plan"):
        assert pilot[k] == fresh[k]
    assert len(pilot["cases"]) == len(fresh["cases"]) == 24
    for k, row in fresh["cases"].items():
        assert row["files"]["home.json"] == pilot["cases"][k]["files"]["home.json"]


def meters(t):
    return np.column_stack(
        ((t["lo"] + t["hi"]) / 2, t["rate"].reshape(len(t["lo"]), -1))
    )


@pytest.fixture(scope="module", params=range(114093, 122093, 1000))
def panels(request):
    seed = request.param
    name = f"L2-{seed}"
    config = load(OLD.parent, "settings.json")[name]
    arms = {}
    for arm in TAGS:
        key = f"shuttle/{name}/{arm}"
        deliveries = []
        for root in (OLD, NEW):
            pin = load(root, "manifest.json")["cases"][key]
            info, tape, hands, seals = records.receive(root, key, pin)
            assert seals == load(root, "receipts.json")[key]
            assert [s["receiver"] for s in seals] == [0, 319]
            deliveries.append((info, tape, hands))
        arms[arm] = deliveries
    return seed, config, arms


def test_fresh_noise(panels):
    seed, config, arms = panels
    release = config["write"]
    decoded = {}
    for arm, ((info, pilot, h1), (again, fresh, h2)) in arms.items():
        assert info == again
        np.testing.assert_array_equal(h1, h2)
        for k in ("close", "lab"):
            np.testing.assert_array_equal(pilot[k], fresh[k])
        for k in ("lo", "hi", "rate"):
            np.testing.assert_array_equal(pilot[k][:release], fresh[k][:release])
        np.testing.assert_allclose(
            pilot["lo"] - pilot["hi"], fresh["lo"] - fresh["hi"], rtol=0, atol=1e-13
        )
        # For each arm remove exactly the declared fresh noise in layout order.
        # The remaining pilot minus fresh discrepancy must be the SAME old
        # error in all arms on every common label, even after paths diverge.
        delta = (meters(fresh) - meters(pilot))[release:]
        rng = np.random.default_rng([seed, TAGS[arm]])
        noise = rng.normal(size=delta.shape) * np.sqrt(3)
        decoded[arm] = noise - delta
        assert not np.allclose(delta, 0)
    for alt in ("b", "sham"):
        n = min(len(decoded["a"]), len(decoded[alt]))
        np.testing.assert_allclose(
            decoded["a"][:n], decoded[alt][:n], atol=1e-12, rtol=0
        )


def test_version_masks_and_projections(panels):
    """Derive both cutoffs from the delivered words and use graph distances."""
    from scipy.stats import chi2

    seed, config, arms = panels
    report = load(HERE, "result.json")["individual"][f"L2-{seed}"]
    release = config["write"]
    a, b, c = [arms[k] for k in ("a", "b", "sham")]
    info = a[0][0]
    mesh = reader.layout(info)
    s = min(len(k[0][2]) for k in (a, b, c))

    def gains(trial):
        rec, tape, _ = trial[0]
        words = records.sphere._codes(rec).reshape(mesh.n, -1, 3).astype(int)
        lo, hi = mesh.pair.T
        slots = (tape["lab"][:s, lo] == hi[:, None]).argmax(2)
        lower = words[lo, np.arange(s)[:, None], slots]
        return lower // 3 % 3 - lower // 27

    def changed(x, y):
        return (
            int(
                np.flatnonzero(
                    (x[release:s] != y[release:s]).reshape(s - release, -1).any(1)
                )[0]
            )
            + release
            + 1
        )

    cutoffs = dict(
        first_order=changed(a[0][1]["lab"], b[0][1]["lab"]),
        first_gain=changed(gains(a), gains(b)),
    )
    adj = np.zeros((mesh.n, mesh.n))
    adj[tuple(mesh.pair.T)] = 1
    dist = shortest_path(adj, indices=config["ring"], unweighted=True, directed=False)
    source = set(config["ring"])
    supports = list(mesh.pair)
    for corner in range(mesh.corners):
        homes = np.flatnonzero((np.asarray(info["faces"]) == corner).any(1))
        supports.extend([homes] * 4)
    after = np.array([dist[:, h].max() for h in supports]) + release + 2
    outside = np.array([source.isdisjoint(h) for h in supports])
    opening = np.arange(len(supports)) < len(mesh.pair)
    triple = {k: (old[0], old[1], new[1]) for k, (old, new) in arms.items()}
    for name, stop in cutoffs.items():
        active = np.arange(release + 1, stop + 1)[:, None] >= after
        live = read.channel(triple, config, stop, "versions")

        def segment(run, index):
            return meters(run[index][1])[release:stop]

        pilot = segment(a, 0) - segment(b, 0)
        pair = segment(a, 1) - segment(b, 1)
        control = segment(a, 1) - segment(c, 1)
        masks = dict(
            all=active,
            outside=active & outside,
            opening=active & opening,
            loop=active & ~opening,
            unrestricted=np.ones_like(active),
        )
        for panel, mask in masks.items():
            r = report[f"{name}/versions/{panel}"]
            assert r["n"] == int(mask.sum())
            np.testing.assert_array_equal(
                live[panel], np.stack([pilot[mask], pair[mask], control[mask]])
            )
            z = pilot[mask] / np.sqrt(6)
            size = np.sqrt(np.sum(z * z))
            np.testing.assert_allclose(size, r["expected"])
            if size == 0:
                assert len(r) == 2
                continue
            for k, vec, tail, expected in (
                ("observed", pair, "residual_tail", z),
                ("control", control, "control_tail", 0),
            ):
                y = vec[mask] / np.sqrt(6)
                np.testing.assert_allclose(np.sum(z * y) / size, r[k], atol=1e-10)
                p = chi2.cdf(np.sum((y - expected) ** 2), len(z))
                np.testing.assert_allclose(2 * min(p, 1 - p), r[tail], atol=1e-10)


def test_combined():
    result = load(HERE, "result.json")
    for name, r in result["combined"].items():
        rows = [v[name] for v in result["individual"].values()]
        assert sum(v["n"] for v in rows) == r["n"]
        size = np.linalg.norm([v["expected"] for v in rows])
        np.testing.assert_allclose(size, r["expected"])
        for k in ("observed", "control"):
            np.testing.assert_allclose(
                sum(v["expected"] * v.get(k, 0) for v in rows) / size, r[k], atol=1e-10
            )
