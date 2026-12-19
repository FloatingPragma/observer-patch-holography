"""Two conditional field forecasts. Only the delivered currents drive the decoder."""

import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.stats import chi2
from ...chime import ports
from ...unison_loom import connection, reader
from .. import response, records
from .prepare import HERE
from .read import ROOT


def hide(info, tape, settings, *, horizon=20):
    chart = {
        key: info[key]
        for key in (
            "neighbors",
            "faces",
            "ballots",
            "partners",
            "level",
            "initial_loads",
        )
    }
    _, _, current, mesh = response.observed(info, tape)
    r = settings["ring"]
    ring = np.isin(mesh.pair, r).all(axis=1)
    u = settings["write"] - 1
    assert u >= 1 and horizon > 0 and len(current) >= u + 1 + horizon
    h = current[: u + 1 + horizon].copy()
    h[u, ring] = 0
    return (
        chart,
        tape["lo"][0] - tape["hi"][0],
        h,
        u,
        [p["path"] for p in settings["paths"]],
    )


def predict(chart, contrast, masked, u, path):
    mesh = connection.Mesh(chart)
    layout = reader.layout(chart)
    np.testing.assert_array_equal(layout.pair, mesh.ends)
    key = {tuple(p): e for e, p in enumerate(layout.pair.tolist())}
    current = masked.copy()
    for i, j in zip(path, path[1:]):
        edge = key[min(i, j), max(i, j)]
        if current[u, edge] != 0:
            raise ValueError("revealed transfer")
        current[u, edge] = 1 if i > j else -1
    z = np.expm1(1j * np.sqrt(connection.S) * contrast / 2)[:, None, None]
    links = np.eye(5) + z * ports.P[layout.port] + z.conj() * ports.Q[layout.port]
    e = np.zeros_like(links)
    rates, opening = [], []
    for i, f in enumerate(current):
        loops, gradient = mesh.evaluate(links)
        if i > u:
            rates.append(connection.channels(loops))
            opening.append(connection.central(e))
        links, e = mesh.step(links, e, f, gradient)
    return np.stack(rates), np.stack(opening)


def score(y, a, b, index):
    def join(data):
        return np.concatenate([d[sel].ravel() for d, sel in zip(data, index)])

    x, m, n = map(join, (y, a, b))
    delta = m - n
    gap = float(np.linalg.norm(delta) / np.sqrt(3))
    if not gap:
        return dict(gap=0, score=None)
    s = float(delta @ (x - (m + n) / 2) / (3 * gap))

    def tail(prediction):
        rss = float(np.sum((x - prediction) ** 2) / 3)
        return float(2 * min(chi2.cdf(rss, len(x)), chi2.sf(rss, len(x))))

    return dict(gap=gap, score=s, tail_a=tail(m), tail_b=tail(n), values=len(x))


def analyze(args, *, horizon=20):
    name, settings, split, info, tape = args
    chart, d, current, u, paths = hide(info, tape, settings, horizon=horizon)
    mesh = reader.layout(chart)
    r = settings["ring"]
    homes = np.array(info["faces"])[r]
    remote_loops = ~np.isin(np.arange(mesh.corners), homes)
    remote_edges = ~np.isin(mesh.pair, r).any(axis=1)
    turn = slice(u + 1, u + 1 + horizon)
    y = tape["rate"][turn], (tape["lo"][turn] + tape["hi"][turn]) / 2
    before = slice(None, split - (u + 1))
    all_ = slice(None)
    groups = dict(
        all=(all_, all_),
        ring=((all_, settings["corner"]), slice(0)),
        outside=((all_, remote_loops), (all_, remote_edges)),
        before=(before, before),
    )

    def report(v):
        a, b = [predict(chart, v, current, u, p) for p in paths]
        return {k: score(y, a, b, cut) for k, cut in groups.items()}

    return name, dict(
        actual=report(d), rounded=report(np.nextafter(d, np.copysign(np.inf, d)))
    )


def jobs():
    cases = json.loads((HERE / "result.json").read_bytes())["cases"]
    settings = json.loads((HERE / "settings.json").read_bytes())
    for k, info, tape in records.cases(ROOT):
        _, name, arm = k.split("/")
        if arm != "sham":
            yield k, settings[name], cases[name]["first_gain"], info, tape
    root = records.ROOT
    for k, pin in json.loads((root / "manifest.json").read_bytes())["cases"].items():
        policy, name, arm = k.split("/")
        if (policy, arm) != ("shuttle", "quiet"):
            continue
        info, tape, _, _ = records.receive(root, k, pin)
        s = settings[name]
        i = s["write"] - 1
        _, _, f, m = response.observed(info, tape)
        for label, p in zip(("a", "b"), s["paths"]):
            key = {tuple(e): j for j, e in enumerate(m.pair.tolist())}
            ring = np.isin(m.pair, s["ring"]).all(axis=1)
            expected = np.zeros(len(m.pair))
            for a, b in zip(p["path"], p["path"][1:]):
                expected[key[min(a, b), max(a, b)]] = 1 if a > b else -1
            if np.array_equal(expected[ring], f[i, ring]):
                yield k + "_" + label, s, cases[name]["first_gain"], info, tape


def run():
    with ProcessPoolExecutor(max_workers=3) as pool:
        return dict(pool.map(analyze, jobs()))


if __name__ == "__main__":
    data = run()
    (HERE / "loops.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    for name, d in data.items():
        print(
            name,
            *[round(d["actual"]["all"]["gap"], 2)],
            *(round(v["score"], 2) for v in d["actual"].values()),
            round(d["rounded"]["all"]["score"], 2),
        )
