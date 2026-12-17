"""Check the two-stock theorem against the release sector. No sampling or other detector records."""

import argparse
import json
from hashlib import sha256
from math import comb, sqrt

import numpy as np

from .....dynamics import Sector
from .bank import FILE, HOLD, ROOT
from .cone import RESULT, fmt

TARGET = ROOT / "two.json"


def sector(row, m):
    n = len(row["stations"])
    active = [(i, i + 1) for i in row["edges"]]
    S = Sector(active, {i: 4 * int(i < m) for i in range(n)}, [0] * (n - 1))
    B = (np.array(S.words) == 4).astype(float)
    assert len(S.words) == comb(n, m) and np.max(np.abs(S.fluxes)) == 0
    assert all(
        np.array_equal(
            B[perm], B[:, [b if i == a else a if i == b else i for i in range(n)]]
        )
        for (a, b), perm in zip(active, S.swaps, strict=True)
    )
    return S, B


def verify():
    rows = json.loads(FILE.read_bytes())["guides"]
    ref = json.loads(RESULT.read_text())
    assert ref["bank_sha256"] == sha256(FILE.read_bytes()).hexdigest()
    checked = []
    for row in rows:
        n = len(row["stations"])
        S, B = sector(row, 2)
        for end in (0, 1):
            p = next(
                x
                for x in ref["panels"]
                if x["guide"] == row["name"] and x["end"] == end
            )
            q = np.eye(n)[-end] - 1 / n
            q /= np.linalg.norm(q)
            launch = B @ q / sqrt(n - 2)
            final = S.evolve(HOLD[-1] * len(S.layers), initial=launch)
            measured = B.T @ (abs(final) ** 2)
            for x, (real, imag) in p["predicted_terminal_contrast"].items():
                estimate = (1 + (n - 4) * (real**2 + imag**2)) / (n - 2)
                actual = measured[int(x)]
                err = p["max_allowance"] + ref["epsilon"] * sqrt(2 * n) + 2e-8
                limit = (n - 4) / (n - 2) * (2 + err) * err
                assert abs(estimate - actual) < limit
                checked.append(
                    {
                        "guide": row["name"],
                        "end": end,
                        "station": row["stations"][int(x)],
                        "prediction": fmt(estimate),
                        "direct_law": fmt(actual),
                        "allowance": fmt(limit),
                    }
                )
    return {
        "kind": "ordered-neutral-sector proof check without new shots",
        "forecast_sha256": sha256(RESULT.read_bytes()).hexdigest(),
        "return": HOLD[-1],
        "max_error": fmt(max(abs(x["prediction"] - x["direct_law"]) for x in checked)),
        "checked": checked,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    text = json.dumps(verify(), indent=2) + "\n"
    if parser.parse_args().check:
        assert TARGET.read_text() == text
        print("Predicted two-neutral probabilities agree with the law.")
    else:
        print(text, end="")
