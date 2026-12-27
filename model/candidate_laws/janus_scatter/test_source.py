"""Cross-check every separation against exact transport of occupied contacts."""

from collections import Counter
import json

from . import law, source, trial


def routes(negative, near, fixed):
    """No page draws. Compute the sign paths from the finite rotation theorem."""
    hits = []
    outgoing = {divmod(slot, 3) for slot in negative}
    for r in range(1, 13):
        incoming = set()
        for h, k in outgoing:
            j = near[h][k]
            incoming.add((j, near[j].index(h)))
        hits.extend((r, k) for j, k in sorted(incoming) if not j)
        calls = Counter(j for j, _ in incoming)
        outgoing = {(j, (k + (1 if fixed or calls[j] < 2 else -1)) % 3) for j, k in incoming}
    return tuple(hits)


def test_all_source_classes():
    rows = json.loads((trial.HERE / "source.json").read_text())
    near = law.network.levels()[1][0].across.tolist()
    for arm, rule in zip(rows, ("scatter", "fixed"), strict=True):
        assert (arm["rule"], arm["count"], arm["first"]) == (rule, 952, 44211000)
        data = [routes(marks, near, rule == "fixed") for _, marks in source.launches()]
        catalogue = [data[i:i+4] for i in range(0, len(data), 4)]
        for label, recorded in arm["selected"]:
            assert json.loads(json.dumps(catalogue[source.SOURCES.index(label)])) == recorded
        for field in ("panels", "ordinal"):
            if field == "ordinal":
                catalogue = [list(map(source.order_only, row)) for row in catalogue]
            for panel in arm[field]:
                predicted = source.report(catalogue, panel["tests"])
                assert json.loads(json.dumps(predicted)) == panel
                assert sum(n*m for n, m in panel["classes"]) == 238
    full = rows[0]["panels"]
    assert full[0]["tied"] == 224
    assert full[1]["candidates"] == full[5]["candidates"] == [31, 59]
    for field in ("panels", "ordinal"):
        assert rows[0][field][3]["candidates"] == [31]
        assert rows[0][field][-1]["candidates"] == [31]
        assert all(row["tied"] == 224 for row in rows[1][field])
