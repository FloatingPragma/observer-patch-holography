"""Three signed records from 57, sent on identifiably different released waves."""

import argparse
import json
from math import sqrt

import numpy as np

from ....receipts import matches
from ....row_19.active_profile.aperture_wedge import incidence, directions, minors
from ...operational_coarea.consensus_code import instrument
from .polarization import incoming, read_polarization
from .receiver import BEARINGS, Crossing, GAIN, calibration, ledgers, trace, wave_vector

from pathlib import Path

HERE = Path(__file__).resolve().parent
MAIN = (5, 6, 7)
HELD = (11, 7, 3)
MOTIONS = [(0, 13, 10), (0, 30, 13), (1, 30, 13), (1, 13, 10), (2, 10, 13), (2, 13, 30)]


def labels(periods, turn=False):
    a, b, c = periods
    return [(-a, a), (2 * b, b), (-c, -2 * c)] if turn else [(a, a), (0, -b), (-c, 0)]


def orient(rays):
    k = np.array([wave_vector(*p) for p in rays])
    return k / np.linalg.norm(k, axis=1)[:, None]


def coupling(size, periods, turn):
    # Face differences at the three owner seams, using the measured
    # opposite orientation of a shared electric link.
    grids = [(-1, 1), (1, 0), (0, -1)]
    contrast = []
    for ray, dy in zip(labels(periods, turn), grids, strict=True):
        shift = np.dot(ray, dy)
        p = np.exp(2j * np.pi * shift / size)
        reading = 3 * (GAIN - round(GAIN * p.real) - 1j * round(GAIN * p.imag))
        if not turn:
            assert reading == 0
        else:
            assert abs(reading) > 0
        contrast.append(abs(reading) / (3 * GAIN))
    return np.array(contrast)


def vectors(w):
    rows = incidence(w)
    fields = []
    for r in rows:
        a = np.asarray(r["at_launch"], int)
        b = np.asarray(r["after_step_times_18"], int)
        fields.append((a, b))
    return fields


def reduce_rays(moving, source, rays):
    gains, raw = moving.press(rays, [1, 1, 1])
    assert min(gains) > 0
    pilots = [trace(moving.size, *r)[0] for r in rays]
    assert len(set(np.round(pilots, 9))) == 3
    received = []
    for row in source:
        encoded = [moving.press(rays, signs) for signs in row]
        atime = np.array([v[0] for v in encoded])
        plain = np.array([v[1] for v in encoded])
        rate = np.abs(minors(*atime))
        baseline = np.abs(minors(*plain))
        simultaneous = np.abs(minors(*(atime / gains)))
        assert np.max(abs(simultaneous - abs(np.array(minors(*row))))) < 1e-10
        received.append(np.vstack([rate, baseline, simultaneous]))
    blank, first, second = received
    assert not blank.any()
    assert np.max(abs(first - second)) < 1e-10
    return first, gains


def rounded(a):
    return np.asarray(a).round(8).tolist()


def panel(n, source, args):
    axis, s, t = args
    moving = [Crossing(n, axis, p, s, t) for p in (1, -1)]
    beta = np.mean([abs(x.beta) for x in moving])
    lapse = np.mean([x.lapse for x in moving])
    assert (
        abs(moving[0].beta + moving[1].beta) < 1e-7
        and abs(moving[0].lapse - moving[1].lapse) < 1e-7
    )
    v = beta * BEARINGS[axis]

    def electric(periods, reverse=False):
        samples = [
            read_polarization(x, source, labels(periods), reverse) for x in moving
        ]
        raw = np.array([s[0] for s in samples])
        gain, amplitude = raw.mean(axis=0)[1:].mean(axis=0)
        return dict(
            mask_gains=rounded(raw[:, :, 0]),
            gains=rounded([gain, amplitude]),
            pressure=round(float(((1 - beta**2) * gain - 1) / beta**2), 7),
            pilot_error_ratio=round(max(s[1] for s in samples), 8),
        )

    def channel(periods, turn=False):
        rays = labels(periods, turn)
        a = np.array([orient(rays) @ v, -orient(rays) @ v])
        arms = []
        rates = []
        for x in moving:
            mark, d = reduce_rays(x, source, rays)
            arms.append(mark)
            rates.append(d)
        # The forecast uses independently measured envelope speed only.
        theory = (1 - a) / sqrt(1 - beta**2)
        measured = np.array(arms).mean(axis=0)
        gain = measured[0, :2].mean()
        amplitude = measured[1, :2].mean()
        ratio = measured[2, :2].mean()
        assert abs(ratio - 1) < 1e-10 and abs(amplitude - 1) < 1e-4
        pressure = ((1 - beta**2) * gain - 1) / beta**2
        return dict(
            rates=rounded(rates),
            max_rate_error=round(float(np.max(abs(theory - rates))), 8),
            gains=rounded([gain, amplitude, ratio]),
            pressure=round(float(pressure), 7),
            common_record_rate=round(float(gain * lapse**2), 8),
            all_pairs=rounded(measured[0]),
        )

    out = dict(
        direction=["radial", "transverse", "oblique"][axis],
        center=[s, t],
        stations=ledgers(n, axis).tolist(),
        records=rounded(moving[0].times),
        hand=rounded(moving[0].hand),
        speed=round(float(beta), 8),
        rate=round(float(lapse), 8),
        clock_residual=round(float(lapse**2 + beta**2 - 1), 9),
        signal=channel(MAIN),
        held=channel(HELD),
        turned=channel(MAIN, True),
        polarized=electric(MAIN),
        polarized_held=electric(HELD),
        one_reversed=electric(MAIN, True),
    )
    assert abs(out["signal"]["gains"][0] - out["polarized"]["gains"][0]) < 1e-5
    assert abs(out["held"]["gains"][0] - out["polarized_held"]["gains"][0]) < 1e-5
    if n >= 4096:
        projection = BEARINGS[axis][0] ** 2
        assert abs(lapse**2 + beta**2 - 1) < 0.0005
        for name in ("signal", "held", "turned"):
            p = projection if name != "turned" else 1 - projection
            assert abs(out[name]["pressure"] + 0.5 * p) < 0.002
            assert out[name]["max_rate_error"] < 0.002
        assert abs(out["one_reversed"]["pressure"] - 0.5 * projection) < 0.002
    return out


def result():
    digest, rim, _, _ = calibration()
    wires, _ = instrument.release(1, 59)
    source = vectors(wires)
    axes = directions(wires)[:, :2]
    assert np.max(abs(axes - orient(labels(MAIN)))) < 1e-10
    assert np.max(abs(axes[:, 0] - orient(labels(MAIN, True))[:, 1])) < 1e-10
    pages = []
    for n in (512, 1024, 2048, 4096):
        pages.append(
            dict(
                period=n,
                speed_unit=round(float(trace(n, 1, 1)[0] * n / (2 * np.pi)), 9),
                direct=rounded(coupling(n, MAIN, False)),
                turned=rounded(coupling(n, MAIN, True)),
                frames=[panel(n, source, arg) for arg in MOTIONS],
            )
        )
        trace.cache_clear()
        incoming.cache_clear()
    return dict(
        chart_manifest_sha256=digest,
        chart_origin=rim,
        level1_journal=instrument.JOURNALS[1],
        level1_manifest_sha256=instrument.run.MANIFESTS[1],
        gain=GAIN,
        source_columns=np.array(source).tolist(),
        frequencies=MAIN,
        held=HELD,
        pages=pages,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise RuntimeError("Run with assertions enabled.")
    data = result()
    if args.verify:
        assert matches(HERE / "measurements.json", data)
        print("Verified moving crossings, three carriers and the 57 rate products.")
    else:
        print(json.dumps(data, indent=2))
