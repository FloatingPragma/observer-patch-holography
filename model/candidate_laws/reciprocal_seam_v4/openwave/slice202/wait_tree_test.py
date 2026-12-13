"""Use only active visits and measured waits to bound the incremental phase."""

import json
from hashlib import sha256

from model.candidate_laws.reciprocal_seam_v4.openwave.slice202 import wait_tree as wt
from model.candidate_laws.reciprocal_seam_v4.openwave.slice202.calibrate_test import (
    arg,
    conj,
    instrument,
    iv,
    near,
)


def reader(trial, eps):
    a, b, c, d, _ = instrument(trial["reference_AB"], trial["active_AB"], eps)
    h, _, _, _, g = instrument(trial["write_AH"], trial["active_AH"], eps)
    x = a * h
    y = b * iv.cos(g)
    z = b * iv.mpc(0, iv.sin(g))
    r = conj(x) * y
    t = conj(x * b) * y * c
    base = abs(x * b) ** 2 + abs(y * c) ** 2 + abs(z * c) ** 2
    det = r.imag * t.real - r.real * t.imag
    assert det > 0.031

    def infer(o, p):
        alpha = 0.5 - near(o, eps)
        beta = (near(p, eps) - base) / 2
        return iv.mpc(
            (beta * r.imag - alpha * t.imag) / det,
            (beta * r.real - alpha * t.real) / det,
        )

    return infer, r, t, base, d


def test_replay():
    saved = json.loads((wt.HERE / "wait_tree.json").read_bytes())
    wt.check(wt.read(saved["receipts"]), saved)
    for receipt in saved["receipts"]:
        rows = receipt["records"]
        for i, v, p in (
            (3361, 115, 0),
            (3363, 114, 0),
            (3372, 116, 2),
            (3375, 115, 1),
            (3366, 117, 0),
        ):
            assert rows[str(i)]["arrival"] == [v, 0 if receipt["level"] == 13 else 2, p]
        for c in receipt["contacts"]:
            for end in (0, 1):
                i, j = c["ends"][end], c["ends"][1 - end]
                x = c["slots"][end]
                r, e, n, port, reverse = rows[str(i)]["source"]
                assert (
                    n[x] == j
                    and port[x] == c["ports"][end]
                    and reverse[x] == c["slots"][1 - end]
                )
                assert r[47] == 1 and r[7] >> x & 1
                assert r[8 + 2 * x] + 256 * r[9 + 2 * x] == c["priority"]
                assert e[x] == c["write"] * (1 - 2 * end)


def test_increment():
    old = (wt.HERE / "calibrate.json").read_bytes()
    saved = json.loads((wt.HERE / "wait_tree.json").read_bytes())
    assert saved["calibration_sha256"] == sha256(old).hexdigest()
    for eps in (1e-14, 1e-7):
        for mode, run in saved["runs"].items():
            y = {}
            for name, tree in run["trees"].items():
                steps = tree["waits"]
                extra = mode == "changed" and name in ("both", "colour")
                recovered = []
                for ref, entry in zip((0, -1), tree["observations"], strict=True):
                    prior = json.loads(old)["experiments"][f"-3,{ref}"]
                    infer, r, t, base, d = reader(prior, eps)
                    first = prior["registered"]
                    q = infer(first["odd2"], first["lower3"])
                    power = q
                    for _ in range(1, steps):
                        power = power * q
                    if not extra:
                        assert abs(0.5 - (r * power).real - entry["odd"]) < 0.0001
                        assert (
                            abs(base + 2 * (t * power).real - entry["lower"]) < 0.0001
                        )
                    if eps == 1e-14:
                        angle = d * (steps + iv.mpf(int(extra)) / 10)
                        z = iv.mpc(iv.cos(angle), -iv.sin(angle))
                        assert abs(0.5 - (r * z).real - entry["odd"]) < 1e-12
                        assert abs(base + 2 * (t * z).real - entry["lower"]) < 1e-12
                    recovered.append(infer(entry["odd"], entry["lower"]))
                y[name] = recovered[0] * conj(recovered[1])
            for label, observed in run["increments"].items():
                a, b = label.split(" to ")
                raised = mode == "changed" and b in ("colour", "both") and a != "colour"
                expected = iv.mpf(11 if raised else 10) / 1080
                q = y[b] * conj(y[a])
                assert q.real > 0
                result = -arg(q) / 6
                assert abs(result - expected) < 0.00002
                assert abs(observed - expected) < 1e-12
