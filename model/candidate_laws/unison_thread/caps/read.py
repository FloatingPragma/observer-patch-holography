"""Only use delivered comparisons, origin labels, signs and meter reports."""

from dataclasses import dataclass
from itertools import combinations
from math import sqrt
from pathlib import Path
import json
import sys
import numpy as np
from ...chime import sphere
from ...unison_loom import connection
from .. import law, run
from ..radial import project
from . import prepare

ROOT = prepare.HERE / "records"
PAD = 1e-7


@dataclass
class Delivery:
    head: dict
    readings: dict
    answers: np.ndarray
    closes: np.ndarray
    flow: np.ndarray
    codes: np.ndarray

    def __len__(self):
        return len(self.flow)


def verify(src, packet):
    if packet["files"] != {n: prepare.digest(src / n) for n in run.booking.FILES}:
        raise ValueError("wrong files")
    log = json.loads((src / "home.json").read_bytes())
    with np.load(src / "pass.npz") as f, np.load(src / "versions.npz") as h:
        tape, book = dict(f), dict(h)
    law.audit(log, tape, book)
    if (
        log["seed"] != int(src.name.split("-")[0])
        or log["passes"] != packet["writes"]
        or log["strict_repairs"] != packet["strict"]
    ):
        raise ValueError("unexpected run")
    first = None
    for home, seal in zip((0, 79), packet["seals"], strict=True):
        head, readings, answers, label = law.deliver(log, tape, book, home)
        if label != seal or "seed" in head or "prepared" in head:
            raise ValueError("seal mismatch")
        if first is None:
            first = head, readings, answers
        else:
            if head != first[0]:
                raise ValueError("different delivered words")
            for k, v in readings.items():
                np.testing.assert_array_equal(v, first[1][k], strict=True)
            np.testing.assert_array_equal(answers, first[2], strict=True)
    return first


def decode(head, readings, answers):
    if "seed" in head or head["level"] != 1:
        raise ValueError("unfiltered receiver")
    t = head["passes"]
    words = sphere._codes(head).reshape(80, t, 3).transpose(1, 0, 2).astype(int)
    closes = words[:, :, -1] // 3 % 3
    a, b = connection.Mesh(head).ends.T
    lab = readings["lab"]

    def gains(i, j):
        loc = lab[:, i] == j[None, :, None]
        if not np.all(loc.sum(2) == 1):
            raise ValueError("missing slot")
        word = words[np.arange(t)[:, None], i, loc.argmax(2)]
        return word // 3 % 3 - word // 27, word // 9 % 3

    flow, other = gains(a, b)
    back, _ = gains(b, a)
    np.testing.assert_array_equal(flow, -back)
    before = np.stack([head["initial_loads"], *closes[:-1]])
    for k in range(t):
        delta = np.bincount(a, flow[k], minlength=80) - np.bincount(
            b, flow[k], minlength=80
        )
        np.testing.assert_array_equal(closes[k] - before[k], delta)
    return Delivery(head, readings, answers, closes, flow, words)


def moments(head):
    v, lam, e, _, _, dims, nu, _ = project.frame(head)
    if dims[0] != 3 or not nu[1] > 1:
        raise ValueError("no dipole")
    a, b = e.T
    g = (v[a, :3] - v[b, :3]) / np.sqrt(lam[:3])
    np.testing.assert_allclose(g.T @ g, np.eye(3), atol=1e-10, rtol=0)
    np.testing.assert_array_equal(e, prepare.design()[0])
    return g


def first(mask):
    k = np.flatnonzero(mask)
    return int(k[0] + 1) if len(k) else None


def change(x, y):
    return first(np.any(x != y, axis=tuple(range(1, x.ndim))))


def inspect(u, v, pairs):
    t = min(len(u), len(v))
    a, b = u.readings, v.readings
    step = change(a["lab"][:t], b["lab"][:t])
    diff = v.flow[0] - u.flow[0]
    changed = np.any(v.flow[:t] != u.flow[:t], axis=1)
    changed[0] = False
    event = first(changed)
    end = event or t
    # Loops are read before the kick, including the first changed later transfer.
    loop = np.max(abs(a["rate"][:t] - b["rate"][:t]), axis=(1, 2))
    n = end - int(event is not None)
    meter = b["close"][:n] - a["close"][:n]
    for k in ("lo", "hi"):
        np.testing.assert_allclose(
            b[k][1:end] - a[k][1:end],
            np.broadcast_to(diff, (end - 1, len(diff))),
            atol=PAD,
            rtol=0,
        )
    first_gap = float(np.max(abs(b["close"][0] - a["close"][0] - diff)))
    err = float(np.max(abs(meter - diff), initial=0.0))

    def crossing(sample):
        i, j = pairs[diff != 0].T
        k = (sample.readings["lab"][:t, i] == j[None, :, None]).argmax(2)
        word = sample.codes[np.arange(t)[:, None], i, k]
        odd = (word // 27 + word // 9 % 3) % 2 == 1
        return (odd & (sample.flow[:t, diff != 0] != 0)).any(1)

    ctrl = first(crossing(u) | crossing(v))
    limit = min(step or t + 1, ctrl or t + 1, n + 1)
    if np.any(u.answers[: limit - 1] != v.answers[: limit - 1]):
        raise ValueError("early hand difference")
    report = dict(
        first_visit=step,
        first_flow=event,
        boundary_visit=ctrl,
        first_sign=change(u.answers[:t], v.answers[:t]),
        common_reads=first(np.any((u.answers[:t] * v.answers[:t]) < 0, axis=1)),
        first_loop=first(loop > PAD),
        through=end,
        loop_error=float(loop[:end].max()),
        electric_error=max(err, first_gap),
        duration=[len(u), len(v)],
    )
    if step is not None:
        i = step - 1
        h = int(np.flatnonzero((a["lab"][i] != b["lab"][i]).any(1))[0])
        affected = np.flatnonzero((pairs == h).any(1) & (diff != 0))
        if i == 0 or len(affected) != 1 or i >= end:
            raise ValueError("unexplained first appointment")
        edge = int(affected[0])
        left, right = pairs[edge]
        delta = int(u.closes[i - 1, left] - u.closes[i - 1, right])
        if not delta:
            raise ValueError("inactive priority change")
        report["trigger"] = dict(
            home=h,
            edge=edge,
            endpoints=pairs[edge].tolist(),
            difference=delta,
            readings=[float(q["close"][i - 1, edge]) for q in (a, b)],
            visits=[q["lab"][i, h].tolist() for q in (a, b)],
        )
    if max(report["loop_error"], report["electric_error"]) > PAD or (
        event is not None and (step is None or step > event)
    ):
        raise ValueError("violated matching limit", report)
    return report


def vector(sample, g, axis):
    f = sample.flow[0]
    d = f @ g
    rem = f - g @ d
    if np.linalg.norm(rem) < 1e-8:
        raise ValueError("missing complement")
    cal = np.column_stack((g @ axis, f / np.linalg.norm(f), rem / np.linalg.norm(rem)))
    tape = sample.readings
    y = (tape["lo"][1:21] + tape["hi"][1:21]) / 2
    meters = np.stack([tape["close"][:20], y])
    # When one polarity is broken the current has circulation.
    # A forecast based on the kick alone is a null on those columns.
    from ..clock_source.read import central

    c = central(sample.head, tape)[1][1:21]
    return dict(
        predicted=(f @ cal).tolist(),
        dynamic=(c @ cal).mean(0).tolist(),
        dipole_cost=float(d @ d / 12),
        signed=(meters @ cal).mean(1).tolist(),
        sign_at_0=int(sample.answers[20, 0]),
    )


def field_control(base, flip):
    from ...chime import ports
    from ...unison_weave.law import setup

    t = base.readings
    m = connection.Mesh(base.head)
    theta = (t["lo"][0] - t["hi"][0]) / np.sqrt(12)
    ax = setup(base.head)[-1]
    c = np.expm1(1j * theta[:, None, None])
    u = np.eye(5) + c * ports.P[ax] + c.conjugate() * ports.Q[ax]
    u, _ = m.step(u, np.zeros_like(u), base.flow[0])
    turns = m.loops(u)
    diff = flip.flow[0] - base.flow[0]
    circulation = np.zeros(m.size)
    for corners, edges, reverse in m.rings:
        circulation[corners] = (diff[edges] * np.where(reverse, -1, 1)).sum(1)
    if np.count_nonzero(circulation) != 2:
        raise ValueError("wrong control")
    shift = circulation[:, None, None] * connection.H * connection.Y
    rotated = turns @ np.array([np.diag(np.exp(a.diagonal())) for a in shift])
    predicted = connection.channels(rotated) - connection.channels(turns)
    y = flip.readings["rate"][1] - t["rate"][1]
    err = float(abs(predicted - y).max())
    if err > PAD:
        raise ValueError("wrong control translation")
    return dict(
        error=err,
        corners=np.flatnonzero(circulation).tolist(),
        norm=float(np.linalg.norm(predicted)),
        observed=float(np.linalg.norm(y)),
        gap=float(np.linalg.norm(predicted) / sqrt(3)),
    )


def analyze(bundle, held):
    base = bundle["pp"]
    pairs, pattern, cls = prepare.design()
    g = moments(base.head)
    axis = prepare.source(pattern, "pm") @ g
    axis /= np.linalg.norm(axis)
    bound = cls != 0
    reports = {}
    for name, s in bundle.items():
        if s.head["ballots"] != base.head["ballots"] or not np.array_equal(
            s.closes[0], base.closes[0]
        ):
            raise ValueError("different appointment or initial repair")
        a, b = pairs[np.any(pattern, axis=0)].T
        for h, k in ((a, b), (b, a)):
            np.testing.assert_array_equal(s.readings["lab"][0, h, 0], k)
        desired = prepare.source(pattern, name)
        np.testing.assert_array_equal(s.flow[0, desired != 0], desired[desired != 0])
        np.testing.assert_array_equal(
            s.flow[0] - base.flow[0], desired - pattern.sum(0)
        )
        np.testing.assert_array_equal(s.answers[0], base.answers[0])
        if held:
            if (
                len(s) not in (21, 22)
                or not s.answers[20, 0]
                or np.any(s.flow[1:20])
                or np.any(s.flow[0] != desired)
            ):
                raise ValueError("wrong hold")
            if np.any(s.closes[:20, bound] != 1):
                raise ValueError("outside mechanism")
            reports[name] = vector(s, g, axis)
    checks = {}
    for left, right in combinations(prepare.ARMS[:-1], 2):
        u, v = bundle[left], bundle[right]
        check = inspect(u, v, pairs)
        if held and (
            check["first_visit"]
            or check["first_flow"]
            or check["first_sign"]
            or check["first_loop"]
            or len(u) != len(v)
        ):
            raise ValueError("changed held reading", check)
        checks[left + "-" + right] = check
    return dict(
        lengths={n: len(s) for n, s in bundle.items()},
        pairs=checks,
        controlled=reports,
        broken=field_control(base, bundle["flip"]),
    )


def report(root=ROOT):
    data = json.loads((root / "manifest.json").read_bytes())
    if any(data[k] != v for k, v in prepare.pin().items()) or list(
        data["cases"]
    ) != list(prepare.BOOK):
        raise ValueError("wrong panel")
    runs = {}
    for seed in prepare.HELD + prepare.FREE:
        arms = {}
        for arm in prepare.ARMS:
            key = f"{seed}-{arm}"
            arms[arm] = decode(*verify(root / key, data["cases"][key]))
        runs[str(seed)] = analyze(arms, seed in prepare.HELD)
    held = [runs[str(seed)] for seed in prepare.HELD]
    groups = {}
    for name in prepare.ARMS:
        blocks = [r["controlled"][name] for r in held]
        a = np.array([r["signed"] for r in blocks])
        m = np.array([r["predicted"] for r in blocks])
        err = sqrt(3 / (20 * len(a)))
        predicted = np.mean([r["dynamic"] for r in blocks], axis=0)
        if name != "flip":
            np.testing.assert_allclose(predicted, m.mean(0), atol=1e-9, rtol=0)
        groups[name] = dict(
            mean=a.mean(0).tolist(),
            expected=m.mean(0).tolist(),
            dynamic=predicted.tolist(),
            dynamic_z=((a.mean(0) - predicted) / err).tolist(),
            dipole_z=(a.mean(0)[:, 0] / err).tolist(),
            se=err,
            z=((a.mean(0) - m.mean(0)) / err).tolist(),
        )
    return dict(
        panel=prepare.digest(root / "manifest.json"),
        cases=runs,
        groups=groups,
        loop_control_separation=float(
            np.linalg.norm([r["broken"]["gap"] for r in runs.values()])
        ),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            report(Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT),
            indent=1,
            allow_nan=False,
        )
    )
