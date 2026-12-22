"""Endpoint bills, conditional phase and a released probe following cancellation."""

import json
from pathlib import Path

from ...receipts import same


def verify():
    from . import (
        blind,
        bracket,
        first,
        free_check,
        interleaved,
        phase,
        price,
        receivers,
        response,
        rounded,
    )

    if not __debug__:
        raise RuntimeError("Use Python without -O")
    graph = response.verify()
    records = receivers.verify()
    audit = free_check.collect()
    spans = bracket.verify()
    assert len(spans["records"]) == audit["pooled"]["-1"]["stable"]
    assert (
        sum(r["spans"][2] for r in spans["records"])
        == audit["pooled"]["-1"]["stable_at_tick_sum"]
    )
    assert audit == json.loads(Path(__file__).with_name("free_check.json").read_text())
    assert audit["raw"] == records["free"]["sha256"]
    for signs, group in records["free"]["groups"].items():
        independent = audit["counts"][signs]
        assert group.get("stable", 0) == independent["stable"]
        assert group.get("refused", 0) == independent["refusal"]
        assert group["left_before"] == independent["departed_before_face"]
    prepared = blind.verify()
    released = first.verify()
    for k, name in (("joint", "held"), ("split", "split")):
        assert (
            abs(
                released["ordinary"][k]["word_and_move"]
                - prepared["native"][name]["free_opening"]
            )
            < 1e-21
        )
    results = {"audit": audit, "turn": prepared, "first": released}
    for name, run in (
        ("interleaved", interleaved.collect),
        ("phase", phase.collect),
        ("price", price.collect),
        ("rounded", rounded.study),
    ):
        results[name] = run()
        assert same(
            results[name],
            json.loads(Path(__file__).with_name(name + ".json").read_text()),
        ), name
    assert results["rounded"]["signed_masses"] == graph["settled"]["counts"]
    assert (
        results["rounded"]["mean"]
        == results["price"]["mean_bill"]
        == graph["settled"]["mean"]
    )
    return dict(response=graph, records=records, **results)
