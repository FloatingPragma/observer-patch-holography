"""Check ancestry by actual commitments and contact opportunities backwards."""

import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.chime import memory
from model.candidate_laws.unison import versions
from model.candidate_laws.unison_thread import law
from model.candidate_laws.unison_thread.reading_check import check_readings
from model.candidate_laws.unison_thread.seat_diamond import influence as reader
from model.candidate_laws.unison_thread.seat_joint import read as joint

pytestmark = pytest.mark.usefixtures("archive_arithmetic")


def saved():
    return json.loads(Path(reader.__file__).with_suffix(".json").read_bytes())


def test_report():
    panel = json.loads(json.dumps(reader.report()))
    check_readings(panel, saved())
    for edge, n, masks in [("408", 40, set(range(8))), ("436", 48, {3, 5, 7})]:
        cases = panel["panels"][edge]["rows"]
        assert len(cases) == 48
        assert sum(c["eligible"] for c in cases) == n
        for c in cases:
            if not c["eligible"]:
                assert edge == "408" and c["dose"] == 0.25
                continue
            assert c["winners4_same"] and c["orders4_same"]
            h = c["homes"]["105"]
            assert h["nearest"] == [6, 4, 2] and h["strict_same"]
            assert (h["earlier_change_by"], h["source_record"], h["nested_copy"]) == (
                5,
                9,
                17,
            )
            assert h["changed_rings"] == ([151] if edge == "408" else [30])
            assert h["norm"] > 7e-7
            expect = 4 if c["mask"] in masks else 0
            assert h["paths"] == [[4, expect, expect]] * 2
            early, quiet = ("110", "242") if edge == "408" else ("242", "107")
            assert not c["homes"][early]["strict_same"]
            assert c["homes"][quiet]["norm"] == 0
            assert all(p["offers4_same"] for p in c["homes"].values())


def roots(head, p):
    with versions.active_reads(law.trigger):
        book = versions.Versions(head, p["consent"][0], p["sign"])
        for t in range(3):
            book.repair(
                p["word"][t],
                p["lo"][t],
                p["hi"][t],
                p["rate"][t],
                p["close"][t],
                p["consent"][t + 1],
                p["lab"][t],
            )
    return book.root


def local_order(head, p):
    # Sort at each endpoint independently using ballot order to break ties.
    neighbors = np.array(head["neighbors"])
    home = np.arange(len(neighbors))[:, None]
    last = p["word"][2, :, -1].astype(int) // 3 % 3
    delta = (last[home] - last[neighbors]) * np.sign(neighbors - home)
    score = delta * p["close"][2, memory.chart(head)[2]] - abs(delta) / 2
    keys = np.array(head["ballots"])[neighbors]
    return np.take_along_axis(neighbors, np.lexsort((-keys, -score)), axis=1)


def backward(labels, h, ends):
    # Add earlier inputs of the same home and the partner at the shared slot.
    # Each label has 3 local slots, with 0 and 3 the opening and close.
    times = [0] * 3
    for finish in range(1, 5):
        pending = [(finish - 1, h, 3)]
        seen = set()
        while pending:
            t, u, k = node = pending.pop()
            if node in seen:
                continue
            seen.add(node)
            if t == 0 and u in ends and k in (0, 3):
                mode = 0 if k == 0 else 2
                times[mode] = times[mode] or finish
            if k:
                v = int(labels[t][u, k - 1])
                if t == 0 and {u, v} == ends:
                    times[1] = times[1] or finish
                pending.extend([(t, u, k - 1), (t, v, labels[t][v].tolist().index(u))])
            elif t:
                pending.append((t - 1, u, 3))
    return times


def test_commitments_and_reverse_paths():
    first = dict(reader.packets(reader.cross_run))
    head = json.loads(first["00"][0]["header"].item())
    base = reader.appointments(head)
    originals = []
    for _, (kind, m), q in joint.prior.packets(joint.run.VIEW, joint.run):
        if kind != "mask":
            break
        p = first[f"0{m}"][0]
        labels = reader.orders(base, p)
        assert np.array_equal(labels[3], local_order(head, p))
        visits = np.array([joint.appointments(q, 3, h) for h in range(320)])
        assert np.array_equal(visits, labels[3])
        originals.append((roots(head, p), labels))
    assert len(originals) == 8
    for edge, rows in [
        ("408", first),
        ("436", dict(reader.packets(reader.volume_run))),
    ]:
        panel = saved()["panels"][edge]
        for case in panel["rows"]:
            p = rows[case["key"]][0]
            labels = reader.orders(base, p)
            assert np.array_equal(labels[3], local_order(head, p))
            other = roots(head, p)
            ref, original = originals[case["mask"]]
            for name, result in case["homes"].items():
                h = int(name)
                imports = [h, *head["neighbors"][h]]
                assert result["strict_same"] == np.array_equal(
                    ref[imports], other[imports]
                )
                assert result["paths"] == [
                    backward(q, h, set(panel["source"])) for q in (original, labels)
                ]
