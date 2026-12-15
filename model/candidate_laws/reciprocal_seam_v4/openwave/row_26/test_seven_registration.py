"""Check the seven home reports and both signed pilot frames without a mount."""

import json

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from ... import source
from ...cell import port_service
from .seven_flow import registration


def test_observer_zero_journal():
    data, _, _ = registration()
    run = source.RUNS / data["run"]
    meta = json.loads((run / "level202-central.json").read_bytes())
    assert (meta["release"], meta["base_seed"]) == (data["release"], data["seed"])
    assert (
        int(meta["observer_native_address"]) - int(meta["key_offset_base"])
        == data["receiver"]
    )
    file = run / meta["journal"]
    assert (
        source.digest(file)
        == meta["journal_file_sha256"]
        == data["files_sha256"][file.name]
    )
    for name in ("keys.u64", "rows.u8", "neighbors.u32", "reverse.u8", "core-mask.u8"):
        assert meta["inputs_sha256"][name] == data["files_sha256"]["material/" + name]
    records = data["records"]
    with np.load(file, allow_pickle=False) as z:
        ids = z["offset_delta"].cumsum()
        want = [r["offset"] for r in records]
        i = np.searchsorted(ids, want)
        np.testing.assert_array_equal(ids[i], want)
        first = z["version_delta"].cumsum(dtype=np.int32)[i]
        np.testing.assert_array_equal(first, [r["receipt"] for r in records])
        np.testing.assert_array_equal(
            z["port_and_load"][i] % 4, [r["home"] for r in records]
        )


def test_both_pilot_frames():
    data, _, chart = registration()
    p = np.asarray(port_service())[:, :3, :3]
    signed = np.einsum("iab,jba->ij", p, p - p.conj()).real
    laplace = 5 * np.eye(12)
    for i, j in CELL_SEAMS:
        laplace[i, j] = laplace[j, i] = -1
    slow = np.linalg.eigh(laplace)[1][:, 1:4]
    np.testing.assert_allclose(signed, 4 * slow @ slow.T, atol=2e-13, rtol=0)

    # The twelve pass differences divided by two are unit pilot vectors.
    n = signed / 2
    u, v, w = n[[3, 1, 10]]
    axes = np.stack([u + v - 2 * w, u - v, u + v + w])
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    # Reflect only the opposite team. The common 0,2 plane stays fixed.
    c = 1 / np.sqrt(5)
    normal = n[8] + w
    np.testing.assert_allclose(normal @ normal, 2 * (1 - c), atol=2e-13, rtol=0)
    normal /= np.linalg.norm(normal)
    opposite = n - 2 * np.outer(n @ normal, normal)
    np.testing.assert_allclose(opposite[[0, 2, 8]], -n[[3, 1, 10]], atol=2e-13, rtol=0)

    b, h = np.sqrt([(1 + c) / 2, (1 - 2 * c) / 3])
    positions = chart.T * [b / np.sqrt(3), b, h]
    index = {r["offset"]: i for i, r in enumerate(data["records"])}
    directed = 0
    for i, r in enumerate(data["records"]):
        for slot in r["slots"]:
            if slot["neighbour"] in index and slot["rank"]:
                j = index[slot["neighbour"]]
                port = slot["port"]
                pilot = n if port in (3, 1, 10) else opposite
                np.testing.assert_allclose(
                    positions[j] - positions[i], axes @ pilot[port], atol=2e-13, rtol=0
                )
                directed += 1
    assert directed == 12
