"""Predict compact-source formation frequencies from independent local repair-cost reads."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.candidate_laws.interval_echo.openwave.electron_field.replay import compare
from model.candidate_laws.interval_echo.openwave.row_04_compact import (
    experiment,
    gateway_bound,
    material_reference as storage,
)
from model.executable_model import cell, federation


SOURCE = Path(storage.__file__).with_suffix(".json")
STOCKS = {
    "vacancy": (1, 0),
    "excess": (0, 1),
    "two_vacancies": (2, 0),
    "opposite_signs": (1, 1),
}


def frequency(read, copies, *, signed=False):
    """Reconstruct the frequency from the full Ramsey and independent timer counts."""
    tape = np.asarray(read["detector_counts"])
    assert np.issubdtype(tape.dtype, np.integer) and np.all(tape >= 0)
    assert np.all(tape.sum(axis=-1) == storage.SHOTS)
    weights = np.array([1, -1, 0])
    if copies == 2:
        weights = np.kron(weights, weights)
    parity = tape[:, :, :-1] @ weights / storage.SHOTS
    signal = parity[0] if copies == 1 else parity[0] - parity[1]
    clock = np.asarray(read["timer_swaps"])
    assert clock.shape == signal.shape and np.issubdtype(clock.dtype, np.integer)
    assert np.all((0 <= clock) & (clock <= storage.SHOTS))
    fit = storage.fit(signal, clock)
    value = fit["frequency_per_clock_gap"]
    if signed:
        tau = 2 * np.arcsin(np.sqrt(clock / storage.SHOTS))
        y = np.asarray(read["y_return_counts"])
        assert y.shape == signal.shape and np.issubdtype(y.dtype, np.integer)
        assert np.all((0 <= y) & (y <= storage.SHOTS))
        orientation = np.dot(2 * y / storage.SHOTS - 1, np.sin(value * tau))
        assert orientation != 0
        value *= np.sign(orientation)
    return float(value), fit["frequency_standard_error"]


def compact_exchange(board, homes):
    """Verify the exchange energy on the whole admitted compact eigenspace."""
    a = sp.Matrix(cell().adjacency().toarray().astype(int).tolist())
    charts = experiment.gateway_table(board)
    for home in homes:
        p = gateway_bound.dark_projector(tuple(charts[home]))
        degree = sp.diag(*map(int, board.degree[12 * home : 12 * (home + 1)]))
        assert p.rank() > 0 and degree * p == 5 * p and a * p == -p
        assert (degree - a) * p / 2 == 3 * p
    return 3


def predict(record, board):
    # These two physical storage comparisons and the exchange calculation are
    # complete before any held source-vs-storage counts enter the analysis.
    calibration = [
        frequency(record["reference_only"][s], 1, signed=True) for s in ("-1", "1")
    ]
    offsets, errors = map(np.array, zip(*calibration, strict=True))
    kappa = offsets.sum() / 2
    exchange = compact_exchange(board, record["home_cells"])
    forecasts = {}
    for degree in (5, 6):
        for stock, (vacancies, excesses) in STOCKS.items():
            copies = vacancies + excesses
            weights = 2.5 * copies + (degree - 5) * np.array([vacancies, excesses])
            predicted = exchange * copies + weights @ offsets
            forecasts[(degree, stock)] = (
                float(predicted),
                float(np.abs(weights) @ errors),
            )

    rows = []
    for (degree, stock), (predicted, calibration_error) in forecasts.items():
        copies = sum(STOCKS[stock])
        observed, fit_error = frequency(record["panels"][str(degree)][stock], copies)
        # The summed standard errors describe the finite count fits. No joint
        # confidence claim or prospective acceptance threshold is made.
        rows.append(
            dict(
                storage_degree=degree,
                stock=stock,
                predicted=predicted,
                observed=observed,
                calibration_se_envelope=calibration_error,
                observed_fit_se=fit_error,
                difference=observed - predicted,
                error_if_exchange_omitted=observed - (predicted - copies * exchange),
            )
        )
    return dict(
        cells=board.cells,
        home_cells=record["home_cells"],
        signed_storage_frequencies=offsets.tolist(),
        fitted_storage_standard_errors=errors.tolist(),
        inferred_kappa=float(kappa),
        compact_exchange_per_copy=exchange,
        readings=rows,
    )


def run():
    data = json.loads(SOURCE.read_text())
    assert data["shots"] == storage.SHOTS and len(data["native"]) == 2
    panels = {
        f"native_{board.cells}": predict(row, board)
        for row, board in zip(
            data["native"], (federation(0), federation(2)), strict=True
        )
    }
    panels["unit_centered_20"] = predict(data["unit_centered_control"], federation(0))
    return {
        "source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
        "shots_per_setting": data["shots"],
        "panels": panels,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if parser.parse_args().write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        compare(result, json.loads(path.read_text()), "compact repair energy")
    for name, panel in result["panels"].items():
        row = next(
            x
            for x in panel["readings"]
            if x["stock"] == "vacancy" and x["storage_degree"] == 6
        )
        print(
            f"{name}: local kappa {panel['inferred_kappa']:.6f}, "
            f"vacancy predicted {row['predicted']:.6f}, measured {row['observed']:.6f}"
        )
