"""Compare the terminal phase statistic with full conditional detector branches."""

import json

import numpy as np
import pytest

from . import axial, residual


def test_round_trips():
    rows = axial.verify()
    for fixed, moving in zip(rows[::2], rows[1::2], strict=True):
        assert not fixed["trip"] and moving["trip"]
        assert abs(fixed["angle"]) < 1e-10
        if moving["control"]:
            assert moving["angle"] == pytest.approx(moving["sign"] * 5 / 3)
            assert abs(moving["tags"][0][0] - fixed["tags"][0][0]) > 0.07
        else:
            axial.close(moving["tags"], fixed["tags"])
            assert fixed["log10_free"] < moving["log10_free"] < -50


def test_phase_mean():
    rows = residual.verify()
    for fixed, moving in zip(rows[::2], rows[1::2], strict=True):
        for a, b in zip(fixed["sample"], moving["sample"], strict=True):
            axial.close(a[2:], b[2:])
        if moving["reference"]:
            axial.close(
                moving["predicted"],
                [-0.048285200349039555, moving["sign"] * 0.5021070955482568],
            )
        else:
            axial.close(moving["predicted"], [0.9308955741778601, 0.0])
            assert moving["visibility"] * (1 - np.cos(1 / 16)) > 0.00181


def replay_until_stop(raw, record):
    s = axial.opening(raw["sign"], raw["control"])
    for kind, index, choice, attempts in record:
        op = axial.law.Opportunity(kind, index, choice)
        for reply in attempts:
            if s.actors(op)[1] == 4 and reply.startswith("RR"):
                assert s.actors(op)[0] == 0
                return s
            words = [{"answer": "ready" if v == "R" else "wait"} for v in reply[:2]]
            words.extend({"answer": int(v)} for v in reply[2:])
            s.compare(op, recorded_choices=words)
    raise AssertionError("missing joint approval at 0–4")


def test_conditional_inversion():
    # On each recorded prefix keep the original failed attempts. Sum the
    # full successful branches at BOTH settings, with all work tags unread.
    # Only the hypothetical sensitivity check inserts an extra rotation.
    for raw in json.loads(axial.RECEIPT.read_text()):
        sign, ref = raw["sign"], raw["control"]
        link = sign * 5 / 3 if raw["trip"] and ref else 0
        for record in raw["trials"]:
            s = replay_until_stop(raw, record)
            for extra in (0, 1 / 16, -0.75):
                a = s.hands[0].copy()
                a[3:5] *= np.exp(-1j * extra) if ref else 1
                a[1:3] *= 1 if ref else np.exp(-1j * extra)
                joint = np.kron(a, s.hands[4])
                recovered = 0j
                for j in (0, 1):
                    op = axial.event(s, [0, 4], j)
                    branches, _ = axial.pair_branches(s, op)
                    tags = np.zeros(5)
                    for key, k in branches.items():
                        if key[:2] == (0, 0):
                            tags[key[-1]] += np.linalg.norm(k @ joint) ** 2
                    assert 0 < tags.sum() < 1
                    kind, address, _, replies = record[-1]
                    for tag, p in enumerate(tags / tags.sum()):
                        # Only the tag at 4 enters T. Marginalize over all
                        # other answers in the successful final detector.
                        answer = [*replies[:-1], replies[-1][:-1] + str(tag)]
                        word = [*record[:-1], [kind, address, j, answer]]
                        x, y, weight, _ = residual.statistic(sign, ref, j, word)
                        recovered += p * complex(x, y) / 2
                axial.close(recovered, weight * np.exp(1j * (link + extra)))
