"""Numerical follow-up on how completely the additive comparison removes all 22 columns."""

import json
import numpy as np

from . import frame, select, wave_audit


def check():
    source = frame.BASE
    info, tape = frame.frame_run.inputs()
    original = json.loads((source / "results.json").read_bytes())
    for f, value in {**original["inputs"], "answers.npy": original["answers"]}.items():
        if select.digest(source / f) != value:
            raise ValueError("different records")
    x = tape["lo"][0] - tape["hi"][0]
    full, direct = wave_audit.forecasts(info, tape["lab"], x)
    y = np.load(source / "answers.npy")
    rows = {}
    for name, k in (("three", 0), ("two", 2)):
        fixed = frame.channel(direct, k)
        surface = frame.channel(full, k)
        observed = frame.centered(frame.channel(y, k))
        design = np.column_stack((frame.stacked(fixed), frame.stacked(1j * fixed)))
        left_axes, s, r, n = frame.residual_axes(surface, fixed)
        floor = float(np.linalg.svd(design, compute_uv=False)[-1])
        if n != 22 or floor < 0.5:
            raise ValueError("unresolved nuisance direction")
        error = float(
            np.linalg.norm(left_axes @ design, 2) * np.linalg.norm(observed) / floor
        )
        q = np.linalg.qr(design, mode="reduced")[0]
        alt, values, b = frame.basis(
            frame.centered(surface) - q @ (q.T @ frame.centered(surface))
        )
        np.testing.assert_allclose(values, s, rtol=1e-10)
        smallest = float(np.linalg.svd(alt @ observed @ b, compute_uv=False)[3])
        saved = original[name]["additive"]["minimum"]
        if abs(smallest - saved) > 1e-8 or error > 1e-8:
            raise ArithmeticError("unresolved projection")
        rows[name] = dict(
            columns=n,
            least=floor,
            projection_error=error,
            qr_minimum=smallest,
            with_guard=frame.rank_score(max(0, saved - 1e-8)),
        )
    return rows


if __name__ == "__main__":
    print(json.dumps(check(), indent=1, allow_nan=False))
