"""Account for stored work conditionally, with the real loop reports held out."""

import json
import numpy as np
from scipy.stats import chi2
from ..exchange import read as energy
from .end import HERE, PIN, ROOT, records, response


def side(info, tape, omit_first):
    _, _, f, _ = response.observed(info, tape)
    d = tape["lo"][0] - tape["hi"][0]
    w = energy.weights(info)
    # Two independent real channels per corner, variance three each.
    var = 6 * (w @ w) / 25
    seen = np.array([energy.potential(z, w) for z in tape["rate"]])
    out = {}
    first = None
    for method in ("law", "reader", "shift"):
        c = []
        delta = np.nextafter(d, np.copysign(np.inf, d)) if method == "shift" else d
        arr = energy.evolve(info, delta, f, reference=method == "law", central=c)
        central = np.array(c)
        central_K = (central**2).sum(1) / 12
        error = np.diff(arr[:, 2]) - arr[1:, 3] - arr[1:, 4]
        assert np.max(abs(error)) < 1e-9
        trial = np.column_stack(
            (
                arr[1:],
                central_K,
                arr[1:, 0] - central_K,
                arr[1:, 2] - arr[1:, 0] - arr[1:, 1],
                np.cumsum(arr[1:, 3:5], axis=0),
            )
        )
        if first is None:
            first = trial
        gap = np.abs(first - trial).max(1)
        failures = np.flatnonzero(gap > 1e-7)
        K, V, H = arr[-1, :3]
        work = arr[:, 3].sum()
        r = -arr[:, 4].sum()
        correction = H - K - V
        np.testing.assert_allclose(H - arr[0, 2] + r, work, atol=1e-8)
        err = (seen - arr[:-1, 1])[int(omit_first) :]
        out[method] = dict(
            initial=arr[0, 2],
            central=central_K[-1],
            other=K - central_K[-1],
            potential=V,
            correction=correction,
            negative_remainder=r,
            work=work,
            max_difference=gap.max(),
            first_disagreement=int(failures[0] + 1) if len(failures) else None,
            last_prediction=arr[-2, 1],
            square=err @ err / var,
            df=len(err),
            worst_balance=np.max(abs(error)),
        )
        # Exploratory paired test, after the absolute checks. Use only real loop
        # errors. The shared first report counts once in the two arms.
        if method == "law":
            baseline = err
        else:
            out[method]["separation2"] = np.sum((err - baseline) ** 2) / var
    return dict(last_seen=seen[-1], last_variance=var, estimates=out)


def run():
    panel = json.loads((HERE / "results.json").read_bytes())
    if (
        records.booking.digest(ROOT / "manifest.json") != PIN
        or panel["manifest"] != PIN
    ):
        raise ValueError("wrong archive")
    cases = {}
    for key, info, tape in records.cases(ROOT):
        _, name, arm = key.split("/")
        cases.setdefault(name, {})[arm] = side(info, tape, arm == "b")
    pairs = []
    for name, arms in cases.items():
        a, b = arms["a"], arms["b"]
        pairs.append(
            (a, b) if panel["cases"][name]["contrast"]["more"] == "a" else (b, a)
        )
    n = len(pairs)
    assert n == 16
    pooled = dict(
        last_seen=sum(a["last_seen"] - b["last_seen"] for a, b in pairs) / n,
        last_se=np.sqrt(sum(a["last_variance"] + b["last_variance"] for a, b in pairs))
        / n,
    )
    for method in ("law", "reader", "shift"):
        split = [(a["estimates"][method], b["estimates"][method]) for a, b in pairs]
        allarms = [arm for pair in split for arm in pair]
        row = {
            k: sum(a[k] - b[k] for a, b in split) / n
            for k in (
                "initial",
                "central",
                "other",
                "potential",
                "correction",
                "negative_remainder",
                "work",
                "last_prediction",
            )
        }
        assert all(a["initial"] == b["initial"] for a, b in split)
        df = sum(r["df"] for r in allarms)
        chisq = sum(r["square"] for r in allarms)
        row.update(
            df=df,
            chi2=chisq,
            tail=2 * min(chi2.cdf(chisq, df), chi2.sf(chisq, df)),
            max_difference=max(r["max_difference"] for r in allarms),
            unstable=sum(r["first_disagreement"] is not None for r in allarms),
        )
        if method != "law":
            size = np.sqrt(sum(a["separation2"] for a in allarms))
            row["expected_margin"] = size / 2
            row["observed_margin"] = (
                (chisq - pooled["law"]["chi2"]) / (2 * size) if size else None
            )
        pooled[method] = row
    return dict(
        manifest=PIN,
        plan=records.booking.digest(HERE / "SPLIT.md"),
        pooled=pooled,
        cases=cases,
    )


if __name__ == "__main__":
    data = run()
    (HERE / "split.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(json.dumps(data["pooled"], indent=1))
