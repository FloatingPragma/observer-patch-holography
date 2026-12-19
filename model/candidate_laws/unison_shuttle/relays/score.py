"""Sequential sharp-null tests with one outcome per selected source and write."""

from hashlib import sha256
import json
import numpy as np
from scipy.special import logsumexp

from .read import HERE, SEEDS, load

RATES = np.ravel(np.array([[1], [-1]]) * 2.0 ** -np.arange(11))
FAMILY = float(np.log(100 / 0.01))
ALL = float(np.log(200 / 0.01))


def groups(data):
    direct = data["src"] == data["e"]
    return dict(
        source=direct,
        other=~direct,
        one=data["d"] >= 1,
        two=data["d"] >= 2,
        three=data["d"] >= 3,
    )


def responses(data):
    y = data["Y"]
    f = data["f"]
    opening = data["Ynext"] - y
    close = data["close"] - y
    average = (opening + close) / 2
    # outcome, last label can be missing, exact cosh normalization
    return dict(
        gain=(f, False, False),
        before=(y, False, False),
        opening=(opening, True, False),
        opening_net=(opening - f, True, False),
        close=(close, False, True),
        close_net=(close - f, False, True),
        both=(average, True, True),
        both_net=(average - f, True, True),
    )


def assess(T, data, mask, outcome, need_next, exact):
    use = mask & (data["t"] < T) if need_next else mask
    times, src, sign, delta = (data[k][use] for k in ("t", "src", "s", "delta"))
    missing = int(np.sum(mask) - len(src))
    cash = np.log(1 / 16)
    if len(src):
        first = np.r_[
            0, 1 + np.flatnonzero((times[1:] != times[:-1]) | (src[1:] != src[:-1]))
        ]
        x = np.add.reduceat(delta * outcome[use], first).astype(float)
        t = times[first]
        s = sign[first]
        assert np.all(np.repeat(s, np.diff(np.r_[first, len(src)])) == sign)
        values = s * x
        raw = np.bincount(t, weights=values, minlength=T + 1)
        variance = np.bincount(t, weights=x * x, minlength=T + 1)
        wagers = []
        for rate in RATES:
            if exact:
                u = rate * values
                terms = np.log(2) - np.logaddexp(0, -2 * u)
                logs = np.bincount(t, weights=terms, minlength=T + 1)
            else:
                logs = rate * raw - 0.5 * rate**2 * variance
            if need_next:
                logs = np.logaddexp(cash, np.log(15 / 16) + logs)
                if missing:
                    logs[-1] = cash
            wagers.append(logs.sum())
        result = float(logsumexp(wagers) - np.log(len(wagers)))
        return dict(
            count=len(src),
            sources=len(first),
            missing=missing,
            sum=float(values.sum()),
            squares=float(x @ x),
            mean=float(values.sum() / len(src)),
            log_e=result,
        )
    return dict(
        count=0,
        sources=0,
        missing=missing,
        sum=0.0,
        squares=0.0,
        mean=None,
        log_e=float(cash) if missing else 0.0,
    )


def compare(T, data):
    targets = groups(data)
    measures = responses(data)
    return {
        name: {key: assess(T, data, mask, *v) for key, v in measures.items()}
        for name, mask in targets.items()
    }


def run():
    return dict(
        receipts=sha256((HERE / "receipts.json").read_bytes()).hexdigest(),
        family=FAMILY,
        joint=ALL,
        histories={key: compare(*load(key)) for key in SEEDS},
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
