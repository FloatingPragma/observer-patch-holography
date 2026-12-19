"""One-sided held comparison of two hand-role counts, with draw custody separate."""

from pathlib import Path
import json
import sys
import numpy as np

from ...chime import sphere
from ...unison_loom import reader
from .. import law, run
from ..passage import settle
from ..ranging import duration, packet
from . import read, extract, score

PLAN = read.HERE / "CONTROL_PLAN.md"
digest = extract.digest


def audit_draws(key, words, rows):
    # Separate implementation audit only. Selection and probabilities take no seed.
    ask = law.trigger(words[: read.EARLY])
    u = np.zeros_like(ask, dtype=float)
    u[ask] = np.random.default_rng([int(key.split("-")[1]), 638]).random(ask.sum())
    count = 0
    for row in rows:
        for role in ("A", "M"):
            (_, _, y), _, end = extract.timing(row["tag"], role)
            if not ask[end - 1, y] or (u[end - 1, y] < row[role]["nominal"][0]) != (
                row[role]["signs"][1] > 0
            ):
                raise ValueError("wrong native answer")
            count += 1
    return count


def held(base, i):
    key = f"L3-{i}3001"
    root = base / f"thread-passage-{i}"
    phase = i == 156
    old = settle.HERE / ("phase_view" if phase else "view")
    if digest(root / "manifest.json") != digest(old / "manifest.json"):
        raise ValueError("wrong original")
    case = settle.cases(old, phase)[key]
    directory = root / key
    if case["files"] != {k: digest(directory / k) for k in run.booking.FILES}:
        raise ValueError("changed files")
    log = json.loads((directory / "home.json").read_bytes())
    with (
        np.load(directory / "pass.npz") as tp,
        np.load(directory / "versions.npz") as bp,
    ):
        tape, book = dict(tp), dict(bp)
    law.audit(log, tape, book)
    seals = []
    for h in (0, 1279):
        info, rt, hand, se = law.deliver(log, tape, book, h)
        if "seed" in info or se != case["seals"][len(seals)] or se["receiver"] != h:
            raise ValueError("delivery mismatch")
        seals.append(se)
        if h == 0:
            words = sphere._codes(info).reshape(1280, -1, 3).transpose(1, 0, 2)
            lab = rt["lab"]
            wins = rt["lo"] > rt["hi"]
            delta = rt["lo"] - rt["hi"]
            signs = hand
        else:
            np.testing.assert_array_equal(
                sphere._codes(info), words.transpose(1, 0, 2).reshape(1280, -1)
            )
            np.testing.assert_array_equal(rt["lab"], lab)
            np.testing.assert_array_equal(rt["lo"] > rt["hi"], wins)
            np.testing.assert_array_equal(rt["lo"] - rt["hi"], delta)
            np.testing.assert_array_equal(signs, hand)
    address = np.full((1280, 1280), -1, int)
    a, b = reader.layout(info).pair.T
    address[a, b] = address[b, a] = np.arange(len(a))
    all_rows, _, _ = read.select(words, lab, wins, address)
    tags = [tag for tag, _ in all_rows if tag[-1] <= read.EARLY]
    clean = [extract.marker(tag, role, lab) for tag in tags for role in ("A", "M")]
    predicted = duration.forecast(info, delta, words, lab, address, clean)
    history = {tag: dict(tag=tag) for tag in tags}
    for entry in predicted:
        if (
            not np.isfinite(entry["uniform"])
            or max(entry["uniform"], entry["error"]) > duration.PAD
        ):
            raise ArithmeticError("unstable prediction")
        tag, role = entry["tag"], entry["role"]
        (_, x, y), r, s = extract.timing(tag, role)
        report = [int(signs[r - 1, x]), int(signs[s - 1, y])]
        history[tag][role] = dict(
            signs=report, nominal=entry["nominal"][:3], uniform=entry["uniform"]
        )
    rows = list(history.values())
    return key, dict(
        manifest=digest(root / "manifest.json"),
        receipts=seals,
        rows=rows,
        draw_check=audit_draws(key, words, rows),
    )


def trial(rows):
    events = set()
    labels = []
    estimates = []
    for item in rows:
        tag = item["tag"]
        if tag[4] <= 22 or tag[-1] > read.EARLY:
            raise ValueError("wrong window")
        result = []
        p = []
        for role in ("A", "M"):
            (_, h, j), t0, t1 = extract.timing(tag, role)
            answer = item[role]
            if (
                (j, t1) in events
                or max(answer["uniform"], 0) > duration.PAD
                or any(abs(k) != 1 for k in answer["signs"])
            ):
                raise ValueError("reused or missing event")
            events.add((j, t1))
            result.append(int(answer["signs"][1] > 0))
            p.append(answer["nominal"][0])
        labels.append(result)
        estimates.append(p)
    return np.array(labels), np.array(estimates)


def evaluate(y, p):
    if not np.isfinite(p).all() or p.min() < 0 or p.max() > 1:
        raise ArithmeticError("invalid forecasts")
    n = len(y)
    diff = int(sum(y[:, 1] - y[:, 0]))
    pmf = np.array([1.0])
    for value in np.concatenate((1 - p[:, 0], p[:, 1])):
        x = min(value + duration.PAD, 1.0)
        pmf = np.convolve(pmf, [1 - x, x])
    return dict(
        n=n,
        positive=y.sum(0).tolist(),
        expected=p.sum(0).tolist(),
        difference=diff,
        expected_difference=float(np.sum(p[:, 1] - p[:, 0])),
        upper_tail=float(np.sum(pmf[n + diff :])),
    )


def group(data):
    summary = {}
    batch = []
    for key, rows in data.items():
        x = trial(rows)
        summary[key] = evaluate(*x)
        batch.append(x)
    return dict(
        starts=summary,
        total=evaluate(*(np.vstack(col) for col in zip(*batch, strict=True))),
    )


def report(base):
    if read.EARLY != duration.END or duration.PAD != 1e-7:
        raise ValueError("changed calibration")
    meta = json.loads(score.DATA.read_bytes())
    if meta["manifest"] != packet.pins()["manifest"] or meta["census"] != digest(
        extract.CASES
    ):
        raise ValueError("changed comparison")
    history = {
        k: [r for r in v["rows"] if r["tag"][-1] <= read.EARLY]
        for k, v in meta["starts"].items()
    }
    discovery = group(history)
    checked = {
        key: audit_draws(key, packet.read(key)[0], rows)
        for key, rows in history.items()
    }
    saved = dict(held(base, i) for i in (155, 156))
    control = group({key: v["rows"] for key, v in saved.items()})
    return dict(
        plan=digest(PLAN),
        source=digest(score.DATA),
        discovery=discovery,
        draw_check=checked,
        control=control,
        records=saved,
    )


if __name__ == "__main__":
    print(json.dumps(report(Path(sys.argv[1])), separators=(",", ":"), allow_nan=False))
