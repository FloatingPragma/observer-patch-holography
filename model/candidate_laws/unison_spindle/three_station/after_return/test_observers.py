"""Recheck the journals, masked comparisons and local projections without a new run."""

import json
from hashlib import sha256

import numpy as np
import pytest
from scipy.stats import chi2

from ....chime import sphere
from ....unison import versions
from . import blind, listen
from .early import start
from .stress import rank

HERE = listen.HERE


def read(path):
    return json.loads(path.read_bytes())


@pytest.mark.parametrize("root", [HERE, start.HERE, rank.HERE])
def test_fresh_deliveries(root):
    manifest = read(root / "manifest.json")
    assert manifest["plan"] == listen.booking.digest(root / "PLAN.md")
    for arm, row in manifest["arms"].items():
        if root == HERE:
            receipts = read(root / "scores.json")["receipts"]["new" + arm]
        elif root == start.HERE:
            key, index = arm.rsplit("-", 1)
            receipts = read(root / "scores.json")[key]["seals"][index]
        else:
            receipts = read(root / "result.json")["receipts"][3 + int(arm)]
        folder = root / "runs" / arm
        for name in ("versions.npz", "home.json"):
            assert listen.booking.digest(folder / name) == row["files"][name]
        meta = read(folder / "home.json")
        sphere.verify(meta)
        assert row["writes"] == meta["passes"] and meta["schedules_checked"] == 2
        assert meta["stop_flags"][-1] != 3
        with np.load(folder / "versions.npz") as book:
            digest = sha256(book["active_root"].tobytes()).hexdigest()
            for r in receipts:
                who = r["receiver"]
                assert r["active_sha256"] == digest
                assert r["last_receipt"] + 1 == r["seal"] == book["seal"][who]
                assert r["local_sha256"] == book["local_root"][who].tobytes().hex()
                front = seen = {who}
                visits = [(who, 0, None)]
                while len(seen) < 1280:
                    front = {j for i in front for j in meta["neighbors"][i]} - seen
                    assert front
                    step = visits[-1][1] + 1
                    visits.extend((j, step, None) for j in sorted(front))
                    seen = seen | front
                versions.check_seal(
                    visits,
                    row["writes"],
                    who,
                    book["active_root"][who],
                    digest,
                    book["hand"][r["last_receipt"], who],
                    book["local_root"][who],
                )


def test_delayed_projections():
    saved = read(HERE / "scores.json")
    with np.load(HERE / "local.npz") as data:
        for key in data:
            home, channel = key.split("_")
            x = data[key]
            panel = saved["groups"][home][channel]
            for label, row in panel["windows"].items():
                start_label, r = map(int, label.split("-"))
                a, b, u, v, w = x[:, start_label - 1 : r].reshape(5, -1)
                d = (a - b) / np.sqrt(6)
                m = (a + b) / 2
                f = d / (np.linalg.norm(d) * np.sqrt(6))
                np.testing.assert_allclose(
                    row["single"], np.array([u - m, v - m, w - m]) @ f
                )
                np.testing.assert_allclose(
                    [row["pair"], row["blank"], row["expected"]],
                    [(u - v) @ f, (v - w) @ f, (a - b) @ f],
                )
    for home in saved["groups"].values():
        for group in home.values():
            assert max(map(abs, group["earlier"])) < 5
            for row in group["windows"].values():
                assert abs(row["blank"]) < 5
                assert abs(row["pair"] - row["expected"]) < 5
                assert (
                    max(
                        abs(
                            np.array(row["single"])
                            - np.array([0.5, -0.5, -0.5]) * row["expected"]
                        )
                    )
                    < 5
                )
    primary = saved["groups"]["494"]
    assert primary["rate"]["windows"]["285-316"]["pair"] > 5
    assert primary["close"]["windows"]["285-316"]["pair"] < 5


def check_scores(observed, positive, negative, choice, scores):
    for label, row in scores.items():
        a, b = map(int, label.split("-"))
        y, p, n = [v[a - 1 : b].ravel() for v in (observed, positive, negative)]
        # Equivalent difference of complete log likelihoods.
        lp, ln = [-np.sum((y - z) ** 2) / 6 for z in (p, n)]
        gap = np.linalg.norm(n - p) / np.sqrt(3)
        rss = -2 * [lp, ln][choice]
        np.testing.assert_allclose(
            [gap, (lp - ln) / gap, rss], [row["gap"], row["score"], row["rss"]]
        )
        assert row["dof"] == len(y)
        assert row["tail"] == pytest.approx(
            2 * min(chi2.cdf(rss, len(y)), chi2.sf(rss, len(y)))
        )


def test_meter_lock_and_precision_failure():
    late = read(HERE / "blind.json")
    assert late["plan"] == listen.booking.digest(HERE / "BLIND_PLAN.md")
    with (
        np.load(HERE / "predictions.npz") as forecast,
        np.load(HERE / "local.npz") as readings,
    ):
        assert np.argwhere(forecast["orders"] == 0).tolist() == [list(blind.HIDDEN)]
        for key in readings:
            home, kind = key.split("_")
            for i, name in enumerate(("000", "100")):
                example = late["readings"][name]
                a, b = forecast[key]
                check_scores(
                    readings[key][2 + i], a, b, i, example["groups"][home][kind]
                )
                np.testing.assert_allclose(
                    a - b, readings[key][0] - readings[key][1], atol=4.0e-14
                )
    for name in ("release", "rounded"):
        assert (
            late["readings"][name]["groups"]["494"]["rate"]["202-316"]["tail"] < 1.0e-6
        )


def resolved(item, move):
    z = item["score"] * (1 - 2 * move)
    return z > 5 and abs(z - 0.5 * item["gap"]) < 5 and item["tail"] > 1.0e-6


def test_original_and_early_interventions():
    for key, case in read(start.HERE / "scores.json").items():
        p = case["pick"]
        idx = (p["label"] - 1, p["edge"])
        logs = [
            read(start.HERE / "runs" / (key + "-" + j) / "home.json")
            for j in ("0", "1")
        ]
        a, b = map(listen.current, logs)
        assert np.argwhere(a != b).tolist() == [[1, p["edge"]], [2, p["edge"]]]
        np.testing.assert_array_equal((a - b).sum(0), 0)
        with np.load(start.HERE / (key + ".npz")) as example:
            assert np.argwhere(example["orders"] == 0).tolist() == [list(idx)]
            initial = example["initial"]
            setup = {k: logs[0][k] for k in blind.drive.LAYOUT}
            for tag, row in case["tests"].items():
                for m in listen.METERS:
                    check_scores(
                        *example[f"{tag}_{m}"], row["move"], row["groups"]["home"][m]
                    )
                    assert resolved(row["groups"]["all"][m]["25-48"], row["move"])
            for i, log in enumerate(logs):
                signs = example["orders"].copy()
                signs[idx] = p["stay"] * (1 - 2 * case["tests"][str(i)]["move"])
                assert start.choose(setup, signs) == p
                np.testing.assert_array_equal(np.sign(initial), signs[0])
                loads = np.asarray(setup["initial_loads"], np.uint8)
                order = blind.drive.connection.candidate.appointments(setup)
                layers = sphere._layers(order[1], order[0])
                for t, v in enumerate(signs):
                    trip = sphere._pass(
                        loads, layers, (v[order[2]] > 0).astype(np.uint8)
                    )
                    np.testing.assert_array_equal(
                        trip, sphere._codes(log).reshape(1280, -1, 3)[:, t]
                    )
            posted = case["tests"]["release"]
            assert not resolved(
                posted["groups"]["home"]["rate"]["25-48"], posted["move"]
            )
