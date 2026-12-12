"""Select comparable repairs by a signal both observers can detect."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json

import numpy as np

from .all_offers import MASKS, QREF, weight
from .pulse import HERE, collider, loop, matches, open_all, release

PRECISION = 10**9
THRESHOLD = 10000
WAIT = 64


def pilots(ch, owners):
    candidates = set()
    for j in range(ch.F):
        if ch.area()[j] != 1:
            continue
        sides = loop(ch, j)
        if len(sides) == 6 and not any(a in owners or b in owners for a, b, _ in sides):
            candidates.add(sides)
    return candidates


def record(ch, stepper, signals, owner_ids):
    sources = {loop(ch, j): j for j in range(ch.F)}
    launch = ch.C[:, [sources[p] for p in signals]].toarray()
    e = np.column_stack([launch, -launch])
    b = np.zeros((ch.F, 4))
    s = stepper(ch)
    arms = []
    for owner in owner_ids:
        _, ports, signs = ch.outward(owner)
        peers = (ch.seam_a[ports] + ch.seam_b[ports] - owner).tolist()
        assert np.max(abs(e[ports])) == 0
        arms.append((ports, signs, dict(owner=owner, peers=peers, ticks=[])))
    for _ in range(WAIT):
        s.step(e, b)
        for ports, signs, data in arms:
            raw = np.rint(e[ports] * signs[:, None] * PRECISION).astype(int)
            np.testing.assert_array_equal(raw[:, :2], -raw[:, 2:])
            data["ticks"].append(raw[:, :2].T.tolist())
    listeners = []
    for _, _, data in arms:
        amplitudes = np.abs(np.asarray(data["ticks"])).max(axis=(0, 2))
        data["maxima"] = amplitudes.tolist()
        listeners.append(amplitudes > THRESHOLD)
    return [a[2] for a in arms], np.logical_and(*listeners).tolist()


def forecast(report, observed, source, pilots, q=QREF):
    r, t = map(Q, report["vacancy"])
    masses = [
        weight(m) * (1, r, t)[a["first"]]
        for m, a in zip(MASKS[:-1], observed, strict=True)
    ]
    use = [mass * arm["heard"][0] for mass, arm in zip(masses, observed, strict=True)]
    total = sum(use)
    p = sum(v * m[0] for v, m in zip(use, MASKS[:-1], strict=True)) / total
    bill = (
        sum(v * Q(arm["y_work"]) for v, arm in zip(use, observed, strict=True)) / total
    )
    assert p == r * q / (1 + q + r * q) and p == (bill - Q(27, 16)) * 16 / 245
    count = sum(v * sum(m) for v, m in zip(use, MASKS[:-1], strict=True)) / total
    assert count == 2 * q / (1 + q) + p * (1 - q) / (1 + q)
    # Use only the open pilots and the measured work in this forecast.
    py = (bill - Q(27, 16)) * 16 / 245
    first, b, c = [
        np.array([v["predicted"] for v in pilots[peer]["filters"]])
        for peer in source["priorities"]
    ]
    predicted = float(py) * first + float((1 - py) * q / (1 + q)) * (b + c)
    observed_loss = sum(
        float(v / total) * np.array(arm["loss"])
        for v, arm in zip(use, source["rows"], strict=True)
    )
    np.testing.assert_allclose(observed_loss, predicted, atol=1e-7, rtol=0)
    return dict(
        predicted=predicted.round(10).tolist(),
        observed=observed_loss.round(10).tolist(),
        vacancy=report["vacancy"],
        no_birth=str(1 - sum(masses)),
        no_common_signal=str(sum(masses) - total),
        retained=str(total),
        y_absent=str(p),
        work=str(bill),
        mean_loss=str(count),
    )


def calculate():
    raw = (HERE / "all.json").read_bytes()
    book = json.loads(raw)
    build, stepper, digests = collider()
    pulses = (HERE / "pulses.json").read_bytes()
    assert sha256(pulses).hexdigest() == book["pulse_sha256"]
    optical = json.loads(pulses)
    assert digests == optical["collider"]
    panels = []
    for source, controls in zip(book["panels"], optical["records"], strict=True):
        assert (source["home"], source["full"]) == (controls["home"], controls["full"])
        forecasts = {a["peer"]: a for a in controls["arms"]}
        home = source["home"]
        w, peers = release({59: 1, 22: 2}[home], home)
        original = open_all(w, home)
        full = build(original, observer=home, full=True)
        live = build(original, observer=home)
        owners = {home, *peers}
        signals = sorted(pilots(live, owners) & pilots(full, owners))[:2]
        assert len(signals) == 2 and peers == source["priorities"]
        rows = []
        for row in source["rows"]:
            enrolled = w["enrolled"].copy()
            if source["full"]:
                enrolled[:] = True
            for i, j in enumerate(w["peers"][home]):
                enrolled[home, i] = enrolled[j, w["back"][home, i]] = not row["mask"][
                    peers.index(j)
                ]
            ch = build(w | dict(enrolled=enrolled), observer=home)
            answers, heard = record(ch, stepper, signals, [home, peers[0]])
            assert heard == [sum(row["mask"]) < 2] * 2
            assert min(answers[1]["maxima"]) > THRESHOLD
            rows.append(
                dict(
                    mask=row["mask"],
                    first=row["first"],
                    y_work=row["y_work"],
                    answers=answers,
                    heard=heard,
                )
            )
        predictions = [
            forecast(case, rows, source, forecasts)
            for case in [
                *source["balanced"],
                source["unbalanced"],
                *source["fixed_bridge"],
            ]
        ]
        panels.append(
            dict(
                home=home,
                full=source["full"],
                signals=signals,
                rows=rows,
                predictions=predictions,
            )
        )
    return dict(
        source_sha256=sha256(raw).hexdigest(),
        release=book["release"],
        manifests=book["manifests"],
        scale=PRECISION,
        threshold=THRESHOLD,
        wait=WAIT,
        panels=panels,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = json.loads(json.dumps(calculate()))
    if p.parse_args().verify:
        assert matches(HERE / "listen.json", data)
        print("Verified both external flashes and both receivers on every active mask.")
    else:
        print(json.dumps(data, separators=(",", ":")))
