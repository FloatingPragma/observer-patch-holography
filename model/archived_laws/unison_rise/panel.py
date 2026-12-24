"""Distributed measurements of the additional reversible port menu."""

import json
from pathlib import Path

import numpy as np

from ..chime import ports
from ..unison import candidate as base, versions
from ..unison.ports import active
from ..unison.round_screen import law, series
from . import candidate, phase, receive

ANGLES = np.pi * np.array([-1 / 3, 1 / 3, -1 / 2, 1 / 2])
SETTINGS = 624


def probabilities():
    # No amplitudes from an observer's retained hand enter this fresh trial.
    regular = np.empty((12, 12, 4))
    muted = np.empty((12, 4))
    for i in range(12):
        u = np.linalg.eigh(ports.P[i])[1][:, -1]
        v = np.linalg.eigh(ports.Q[i])[1][:, -1]
        state = active.ray((u + v) / np.sqrt(2))
        yes = active.ray((u + 1j * v) / np.sqrt(2))

        def probability(U):
            branches = ports.sharp_record(
                [yes, active.EYE - yes], U @ state @ U.conj().T
            )
            return np.trace(branches[0]).real

        for j in range(12):
            for k, t in enumerate(ANGLES):
                turn = ports.drive(t * np.eye(12)[j])
                regular[i, j, k] = probability(turn)
                if j == 11:
                    muted[i, k] = probability(ports.drive(np.zeros(12)))
    return np.concatenate((regular.ravel(), muted.ravel()))


class Panel(candidate.Transition):
    width = 15

    def open(self, log):
        super().open(log)
        self.meter = np.random.default_rng([log["seed"], 3191])
        self.prob = np.tile(probabilities(), 2)

    def measure(self, n):
        theta, rows = super().measure(n)
        rows[: 2 * SETTINGS, 14] = self.meter.binomial(phase.COPIES, self.prob)
        rows[2 * SETTINGS :, 14] = -1
        return theta, rows


def acquire(name):
    if name == "panel":
        lab = Panel(0, "vacuum", 11)
        field_name = "quiet"
        log, data, book = base.simulate(3, 25501, meter=law.Arc(), lab=lab)
    elif name == "reach":
        lab = Panel(158, "vacuum", 13)
        field_name = "early"
        log, data, book = base.simulate(3, 4804, meter=series.Series(), lab=lab)
    else:
        raise ValueError("no such calibration")
    versions.audit(log, data, book)
    folder = receive.ROOT / name
    folder.mkdir(exist_ok=True)
    with np.load(receive.ROOT / field_name / "field.npz", allow_pickle=False) as field:
        for k, v in field.items():
            np.testing.assert_array_equal(data[k], v)
    (folder / "home.json").write_text(
        json.dumps(log, sort_keys=True, separators=(",", ":")) + "\n"
    )
    np.savez_compressed(folder / "lab.npz", lab=data["lab"], **book)


def read(column):
    if (
        column.ndim != 2
        or column.shape[1] != 1280
        or not len(column)
        or np.any(column[:, 1248:] != -1)
        or np.any(column[:, :1248] < 0)
        or np.any(column[:, :1248] > phase.COPIES)
        or column.dtype.kind != "i"
    ):
        raise ValueError("invalid distributed panel")
    rates = column[:, :1248].reshape(-1, SETTINGS).mean(axis=0) / phase.COPIES
    full = rates[:576].reshape(12, 12, 4)
    muted = full.copy()
    muted[:, 11] = rates[576:].reshape(12, 4)
    n = 2 * phase.COPIES * len(column)
    # Hoeffding for each quadratic form. A quarter-net has at most 9^12 points.
    radius = 2 * np.sqrt((38 / 3) * np.log(2 * 9**12 / 0.05) / (2 * n))

    def summary(signs):
        response = active.extract(signs)
        lower = np.linalg.eigvalsh((response + response.T) / 2)
        return dict(
            symmetric_spectrum=lower.tolist(),
            singular=np.linalg.svd(response, compute_uv=False).tolist(),
            response=response.tolist(),
        )

    main = summary(full)
    return dict(
        trials_per_setting=n,
        settings=SETTINGS,
        intervals=len(column),
        error95=float(radius),
        lower95=float(main["symmetric_spectrum"][0] - radius),
        regular=main,
        muted=summary(muted),
    )


def audit(name):
    log, tape, signs, receipts, lab = receive.load(name)
    other, field, hands, baseline, common = receive.load(
        "quiet" if name == "panel" else "horizon"
    )
    if log != other or set(tape) != set(field):
        raise ValueError("different repair experiment")
    for k in field:
        np.testing.assert_array_equal(tape[k], field[k])
    np.testing.assert_array_equal(hands, signs)
    np.testing.assert_array_equal(lab[:, :, :14], common)
    receive.laboratory(log, lab[:, :, :14])
    return dict(
        receipts=receipts,
        matched=baseline,
        common_active_columns_equal=True,
        selected=read(lab[:, :, 14]),
    )


if __name__ == "__main__":
    result = {}
    for name in ("panel", "reach"):
        acquire(name)
        result[name] = audit(name)
        r = result[name]["selected"]
        print(name, r["lower95"], r["error95"], r["muted"]["singular"][-1])
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
