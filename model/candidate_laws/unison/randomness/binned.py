"""Thermal comparison after actual split binning with a worst-case rounding bound."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from .. import observer, reader
from . import thermal

CAP = Path(__file__).parents[1] / "capacity" / "results.json"


def rounded(tape, radius, step, s):
    def mid(x):
        if np.any((x < -radius) | (x >= radius)):
            raise ValueError("tail report, mark unavailable")
        return (np.floor(x / step) + 0.5) * step

    y = mid((tape["lo"] + tape["hi"]) / 2)
    d = mid((tape["lo"] - tape["hi"]) * np.sqrt(s) / 2)
    return dict(
        lo=y + d / np.sqrt(s),
        hi=y - d / np.sqrt(s),
        rate=mid(tape["rate"]),
        close=mid(tape["close"]),
    )


def run():
    cap = json.loads(CAP.read_text())
    step = 2.0 ** (-cap["quantization_bits"])
    radius2 = 0
    flag = 0
    parts = []
    for path in cap["paths"]:
        addr = path["address"]
        log, tape, _, _ = observer.receive(addr)
        if (
            path["source"] != log["records_sha256"]
            or path["passes"] != log["passes"]
            or sha256((reader.ROOT / addr / "pass.npz").read_bytes()).hexdigest()
            != path["tape"]
        ):
            raise ValueError("capacity source mismatch")
        s = 1 / (3 * (log["level"] + 1))
        raw = rounded(tape, path["report_radius"], step, s)
        J = reader.verify(log, raw)[0]
        inp = reader.basis_inputs(log, raw, J)
        parts.append(
            thermal.sufficient(
                *thermal.information(
                    *(inp[key] for key in ("k", "y", "z", "p", "d", "s"))
                )
            )
        )
        radius2 += s * (step / 2) ** 2 * 2 * (raw["close"].size + raw["rate"].size)
        flag += path["finite_flag_or_tail_upper"]
    n, u = (np.concatenate(a) for a in zip(*parts))
    low, high = chi2.ppf([0.025, 0.975], len(u))
    radius = float(np.sqrt(radius2))
    rows = []
    for v in (0.5, thermal.V, thermal.HOT):
        norm = np.linalg.norm(u / np.sqrt(v + n))
        box = [max(0.0, norm - radius) ** 2, (norm + radius) ** 2]
        rows.append(
            dict(variance=float(v), binned_chi2=float(norm**2), compatible_analog=box)
        )
    return dict(
        certificate=sha256(CAP.read_bytes()).hexdigest(),
        width=step,
        directions=len(u),
        nominal_failure_bound=flag,
        norm_change_bound=radius,
        central95=[low, high],
        controls=rows,
    )


if __name__ == "__main__":
    result = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(result)
