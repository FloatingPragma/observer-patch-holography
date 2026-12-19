"""Two constant home clocks. Allow their unknown relative calibration to cancel."""

import argparse
import json
from pathlib import Path
from hashlib import sha256

import numpy as np

from . import order, sky, queue_check

HERE = sky.HERE


def validate(data):
    t = np.arange(len(data))
    if data.shape != (len(t), 2, 2) or np.any(np.diff(data, axis=0) < 0):
        raise ValueError("wrong shape or local order")
    for k in range(2):
        p, f = data[:, k].T
        if np.any(p >= t) or np.any(f <= t):
            raise ValueError("simultaneous close")
        # f(i) <= j iff i <= p(j) for the reverse view.
        other = data[:, 1 - k, 0]
        if not np.array_equal(f, np.searchsorted(other, t, side="left")):
            raise ValueError("inconsistent shared order")


def export(root, dest):
    panel = root.name
    key = sky.KEYS[panel]
    pin = json.loads((HERE / "observed" / (panel + "_order.json")).read_bytes())
    if pin["manifest"] != sky.run.booking.digest(root / "manifest.json"):
        raise ValueError("manifest")
    traces = []
    for who in order.HOMES:
        info, tape, _, seals = sky.run.receive(key, who, root)
        if (
            seals != pin["seals"]
            or sha256(np.ascontiguousarray(tape["lab"]).view("u1")).hexdigest()
            != pin["lab"]
        ):
            raise ValueError("delivery")
        keep, q, _ = sky.source(info)
        if who == 0:
            edges, orders = order.links(info, tape["lab"])
            writes = np.arange(info["passes"] + 1)
            home = np.stack(
                [
                    order.trace(
                        edges, orders, np.full_like(writes, h), writes, homes=(ref,)
                    )[:, 0, :]
                    for ref, h in ((0, 1279), (1279, 0))
                ],
                axis=1,
            )
            del orders
        else:
            check, home = queue_check.independent(
                info, tape["lab"], q.argmin(axis=1), keep + 1
            )
            np.testing.assert_array_equal(check, order.read(panel)[-1])
        del tape
        validate(home)
        traces.append(home)
    np.testing.assert_array_equal(*traces)
    dest.mkdir(parents=True, exist_ok=True)
    f = dest / (panel + "_stations.npy")
    np.save(f, traces[0], allow_pickle=False)
    meta = dict(
        file=sky.run.booking.digest(f),
        sources=sky.run.booking.digest(HERE / "observed" / (panel + "_order.json")),
        plan=sky.run.booking.digest(HERE / "STATIONS_PLAN.md"),
    )
    f.with_suffix(".json").write_text(json.dumps(meta, indent=1) + "\n")
    print(key, meta["file"], flush=True)


def read(panel):
    f = HERE / "observed" / (panel + "_stations.npy")
    meta = json.loads(f.with_suffix(".json").read_bytes())
    if (
        meta["file"] != sky.run.booking.digest(f)
        or meta["sources"]
        != sky.run.booking.digest(HERE / "observed" / (panel + "_order.json"))
        or meta["plan"] != sky.run.booking.digest(HERE / "STATIONS_PLAN.md")
    ):
        raise ValueError("broken record")
    data = np.load(f, allow_pickle=False)
    validate(data)
    return data


def limit(data, minimum=1):
    p, f = data.T
    times = np.arange(len(p))
    take = (times > 0) & (p >= 0) & (f < len(f))
    t = times[take]
    p, f = p[take], f[take]
    if len(t) < 2:
        raise ValueError("no comparison")
    if not (np.diff(t) == 1).all() or not 1 <= minimum < len(t):
        raise ValueError("unavailable span")
    top = None
    for i in range(len(t) - minimum):
        delta = t[i + minimum :] - t[i]
        product = (p[i + minimum :] - p[i] + 1).astype("i8") * (
            f[i + minimum :] - f[i] + 1
        )
        k = int((product / delta**2).argmin())
        num, den = int(product[k]), int(delta[k]) ** 2
        if top is None or num * top[1] < den * top[0]:
            top = num, den, i, i + minimum + k
    num, den, i, j = top
    return dict(
        first=int(t[0]),
        last=int(t[-1]),
        events=len(t),
        witness=np.column_stack([t, p, f])[[i, j]].tolist(),
        numerator=num,
        denominator=den,
        rate_bound=(num / den) ** 0.5,
    )


def relay(times):
    # Observed future delay, with a lower bound past the end for missed closes.
    lag = times - np.arange(len(times))
    live = times < len(times)
    fastest = int(lag[live].min())
    # A censored launch cannot arrive earlier than either the stop + 1
    # or the nominal travel time. It need not arrive exactly at stop + 1.
    completed = np.where(live, lag, np.maximum(lag, fastest))
    slowest = int(completed.max())
    return dict(
        minimum=fastest,
        maximum_at_least=slowest,
        slack=slowest - fastest,
        censored=int((~live).sum()),
        extreme_launches=[
            int(np.flatnonzero(live & (lag == fastest))[0]),
            int(completed.argmax()),
        ],
    )


def score(data, minimum=1):
    validate(data)
    limits = [limit(a, minimum) for a in data.transpose(1, 0, 2)]

    def ratio(v, h):
        (_, p, f), (_, q, g) = v["witness"]
        return (1 + q - p + 2 * h) * (1 + g - f + 2 * h) / v["denominator"]

    def pair(h):
        return ratio(limits[0], h) * ratio(limits[1], h)

    a, b = 0.0, float(len(data))
    for _ in range(55):
        m = (a + b) / 2
        if pair(m) < 1:
            a = m
        else:
            b = m
    return dict(
        reference_0=limits[0],
        reference_1279=limits[1],
        product=pair(0),
        required_radar_factor_product=1 / pair(0),
        necessary_half_width=a,
    )


def followup(panel):
    data = read(panel)
    routes = [relay(data[:, k, 1]) for k in (0, 1)]
    return dict(
        arrive_0=routes[0],
        arrive_1279=routes[1],
        maximum_static_range=sum(r["minimum"] for r in routes) / 2,
        required_extra=max(r["slack"] for r in routes),
        long_spans={
            str(m): score(data, m) for m in [10, 100, 1000] if m < len(data) - 35
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--followup", action="store_true")
    parser.add_argument("--dest", type=Path)
    args = parser.parse_args()
    if args.archive:
        if not args.dest:
            parser.error("supply a destination")
        export(args.archive, args.dest)
    else:
        print(
            json.dumps(
                {
                    panel: (followup(panel) if args.followup else score(read(panel)))
                    for panel in sky.KEYS
                },
                indent=1,
                allow_nan=False,
            )
        )
