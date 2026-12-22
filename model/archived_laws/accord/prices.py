"""Predict from recorded price and prior binary replies, discarding the axis."""

from hashlib import sha256
import gzip
import json
from math import sqrt
import numpy as np
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main():
    raw = gzip.decompress((HERE / "observer0.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest() == json.loads((HERE / "audit.json").read_text())["pin"]
    )
    book = json.loads(raw)["result"]["delivered"]
    info = json.loads((HERE / "memory.json").read_text())
    M = {r["j"]: np.array(r["instrument"]) for r in info["rows"] if r["g"] == 0.5}
    v = {h: np.eye(2)[int(d["cost"] > 2)] for h, d in enumerate(book)}
    labels = {h: d["j"] for h, d in enumerate(book)}
    origin = list(range(20))
    idx = [0] * 20
    trials = []
    while True:
        pending = False
        for h, row in enumerate(book):
            if idx[h] == len(row["records"]):
                continue
            pending = True
            a = row["records"][idx[h]]
            i, j = [s // 12 for s in a["seam"]]
            if a["version"] == [idx[i] + 1, idx[j] + 1]:
                break
        else:
            assert not pending
            break
        for owner, y in zip([i, j], a["mark"], strict=True):
            k = origin[owner]
            lab = labels[k]
            p = v[k] @ M[lab][1].sum(axis=1)
            trials.append((owner, lab, y, p, v[k][1]))
            w = v[k] @ M[lab][y]
            v[k] = w / w.sum()
            idx[owner] += 1
        if a["before"] != a["after"]:
            origin[i], origin[j] = origin[j], origin[i]
    rows = []
    for who in ("zero", "everyone"):
        for lab in (1, 2):
            u = np.array(
                [
                    r[2:]
                    for r in trials
                    if r[1] == lab and (who == "everyone" or r[0] == 0)
                ]
            )
            if not len(u):
                continue
            y, p, b = u.T
            delta = (2 * lab + 1) * (b - 0.5)
            slope = (M[lab][1].sum(axis=1) @ np.array([-1.0, 1.0])) / (2 * lab + 1)
            mid = M[lab][1].sum() / 2
            np.testing.assert_allclose(p, mid + slope * delta, atol=1e-11)
            info = float(delta @ delta)
            rows.append(
                dict(
                    panel=who,
                    j=lab,
                    questions=len(u),
                    ready=int(sum(y)),
                    forecast=sum(p),
                    log_vs_fair=np.log(2 * np.where(y, p, 1 - p)).sum(),
                    calibrated=slope,
                    score_estimate=delta @ (y - mid) / info,
                    scale=sqrt((delta**2) @ (p * (1 - p))) / info,
                )
            )
    out = dict(rows=rows, terminal_expected=sum(b[1] for b in v.values()))
    print(rows)
    HERE.joinpath("prices.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
