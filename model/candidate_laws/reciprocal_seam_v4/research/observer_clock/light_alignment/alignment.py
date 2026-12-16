"""Match three lists of charge contrasts using conservation of one lower per receiver."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

INPUT = "aff41021104afd40c37f23c4588747ce22ab687821967aac32199421ca28ed4d"
MANIFEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
TRACE = Path(__file__).with_name("contrasts.json")
START, TRAIN, HELD = 144, 32, 16
OPTIONS = tuple(product(range(25), (1, 2)))
# Twice the absolute residual in millionths. At each of the three
# homes T2 adds two rounded numbers, L3 uses just one.
TOL = np.array([6, 3])
CHANNELS = {"total": [0], "field": [1], "both": [0, 1]}


def extract(path):
    raw = Path(path).read_bytes()
    if sha256(raw).hexdigest() != INPUT:
        raise ValueError("Unexpected Collider input")
    data = json.loads(raw)
    if (data["law"], data["release"], data["cut"], data["shot"]) != (
            "reciprocal_seam_v4", "20261203-electric-seams-v1", "level202-r13952", 0):
        raise ValueError("Unexpected release")
    groups = []
    for key in ("first_region", "second_region"):
        region = data["settled"][key]
        if region["manifest"] != MANIFEST:
            raise ValueError("Unexpected run")
        for record in region["receivers"]:
            values = [record["curve"]["light"], record["curve"]["static"], record["curve_three"]]
            micro = np.asarray(values)*10**6
            if micro.shape != (3, 3, 241) or not np.all(abs(micro-np.rint(micro)) < 1e-8):
                raise ValueError("Expected three rounded records at each of 241 stops")
            light, static, higher = np.rint(micro).astype(int)
            groups.append(dict(region=region["region"], source=region["source"]["homes"],
                               homes=record["homes"], total=(light+static).tolist(),
                               field=higher.tolist()))
    return dict(input_sha256=INPUT, manifest_sha256=MANIFEST, groups=groups)


def packets(group):
    return np.stack((group["total"], group["field"]), axis=-1)


def windows(records, offsets, stride):
    """Supply equal-length end excerpts with fresh local zeros. Keep truth outside the fit."""
    a, b = offsets
    width = max(x+v*(TRAIN-1) for x, v in OPTIONS)+1
    return (records[0, START-a:START-a+width],
            records[1, START:START+TRAIN*stride:stride],
            records[2, START-b:START-b+width])


def align(left, centre, right, channels, *, exact=False):
    """Each endpoint chooses its own start and stride. All hypotheses see the same stops."""
    idx = np.array([x+v*np.arange(TRAIN) for x, v in OPTIONS])
    residual = abs(left[idx][:, None]+centre+right[idx][None, :])
    excess = (2*residual-(0 if exact else TOL))[..., channels].max(axis=(2, 3))
    return [(OPTIONS[i], OPTIONS[j]) for i, j in np.argwhere(excess <= 0)], excess


def ordered(records, offsets, stride):
    strips = windows(records, offsets, stride)
    results = {}
    for name, channels in CHANNELS.items():
        fits, excess = align(*strips, channels)
        if len(fits) != 1:
            results[name] = dict(matches=len(fits))
            continue
        ((a, v), (b, w)), = fits
        n = np.arange(TRAIN, TRAIN+HELD)
        # Reopen the remaining endpoint packets only after the fit.
        x = START-offsets[0]+a+v*n
        y = START-offsets[1]+b+w*n
        if max(x[-1], y[-1]) >= records.shape[1]:
            raise ValueError("Prediction outside available endpoints")
        predicted = -records[0, x]-records[2, y]
        observed = records[1, START+stride*n]
        error = abs(predicted-observed)[:, channels]
        results[name] = dict(matches=1, correct=(a, b, v, w) == (*offsets, stride, stride),
                             maximum_micro=error.max(axis=0).tolist(),
                             failures=int((2*error > TOL[channels]).sum()),
                             next_excess=int(excess[excess > 0].min()))
    return results


def unordered(records):
    """Count all compatible endpoint pairs. No monotonicity or no-reuse constraint."""
    pair = records[0, :, None, :]+records[2, None, :, :]
    totals = np.zeros((4, 3), dtype=int)
    for i, packet in enumerate(records[1]):
        gap = 2*abs(pair+packet)-TOL
        ok = gap <= 0
        if not ok[i, i].all():
            raise ValueError("Known match violates conservation")
        for j, mask in enumerate((ok[..., 0], ok[..., 1], ok[..., 0] & ok[..., 1],
                                  (gap[..., 0] <= 60) & (gap[..., 1] <= 60))):
            totals[j, min(2, np.count_nonzero(mask))] += 1
    return dict(zip((*CHANNELS, "noisy"), totals.tolist(), strict=True))


def run(data):
    groups = data["groups"]
    rng = np.random.default_rng(20261215)
    rows = []
    for i, group in enumerate(groups):
        records = packets(group)
        offsets = tuple(map(int, rng.integers(0, 25, size=2)))
        wrong = records.copy()
        wrong[2] = packets(groups[(i+1) % len(groups)])[2]
        bad, _ = align(*windows(wrong, offsets, 1), CHANNELS["both"])
        rows.append(dict(homes=group["homes"], offsets=offsets,
                         regular=ordered(records, offsets, 1),
                         decimated=ordered(records, offsets, 2),
                         unordered=unordered(records), wrong_group=len(bad)))
    return rows
