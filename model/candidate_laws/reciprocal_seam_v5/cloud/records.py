"""Check the two primary summaries against independent catalogue tallies."""

from .archive import RECEIPTS, SLICE, read_verified


def compare(doc, primary, field):
    s = doc["summary"]
    core = s["core"]
    refs = primary["core_reference_counts"]
    granted = primary["core_acquisitions_by_reference"]
    probes = primary["core_probe_status_counts"]
    assert __debug__ and primary["all_core_dependencies_certified"]
    assert primary["reported_owners"] == core == sum(refs) == sum(probes)
    assert primary["owners_including_halo"] == s["owners"]
    assert primary["law"] == doc["law"]
    assert refs[1:] == [
        s[x]
        for x in [
            "home_single",
            "held_birth",
            "mobile_home",
            "mobile_birth",
            "lost_mate",
        ]
    ]
    assert sum(granted) == s["booked"] == probes[1] == granted[1] + granted[2]
    assert probes[0] == probes[6] == 0
    assert probes[2] == refs[0] and probes[9:] == refs[3:]
    assert 0 <= refs[2] - 2 * s["both_retained"] <= s["crossing"]
    assert (
        primary["initial_squares"] - primary["terminal_squares"] == 2 * s["all_strict"]
    )
    assert primary["strict_both_core"] == s["strict"]
    assert primary["residual_strict_both_core"] == s["residual_strict"]
    assert sum(s["terminal"]) == sum(s["transitions"]) == core
    for k, value in enumerate(s["terminal"]):
        assert sum(s["transitions"][k::7]) == value
    q = field["counts"]
    assert q["gauss_residual_failures"] == 0
    for name, count in (
        ("strict_seams", "all_strict"),
        ("odd_seams", "all_odd"),
        ("quiet_seams", "all_quiet"),
        ("odd_exchanges", "all_exchanges"),
        ("abstained_seams", "all_abstained"),
    ):
        assert q[name] == s[count]
    if core == s["owners"]:
        assert q["sum_primary_flux_squared"] == s["price_times_18"]
        assert q["booked_swaps"] == s["booked"]
    return granted


def receipt(name, doc, root=RECEIPTS):
    def material(filename):
        key = name + "/material/" + filename + ".json"
        return read_verified(key, doc["files"][key]["sha256"], root)

    primary = material("summary")
    field = material("electric-summary")
    compare(doc, primary, field)
    if name == SLICE:

        def extra(file):
            key = name + "/" + file + ".json"
            return read_verified(key, doc["files"][key]["sha256"], root)

        compare_exchanges(doc, extra("journals/histories"), extra("journals/exchanges"))
        assert len(extra("catalogue/central")) == 21
    return primary, field


def compare_exchanges(doc, histories, exchanges):
    """Cross-check all 49 reports on the seven receivers' own clocks."""
    from .archive import HOME, OBSERVERS

    assert doc["run"] == SLICE
    files = doc["files"]

    def pin(name):
        return files[SLICE + "/journals/" + name]["sha256"]

    assert histories["exchanges_sha256"] == pin("exchanges.json")
    records = {x["receiver"]: x for x in histories["records"]}
    assert len(histories["records"]) == len(records) == 7 and set(records) == set(
        OBSERVERS
    )
    assert (
        records[HOME]["raw_origin_rows_sha256"]
        == doc["journal"]["raw_origin_rows_sha256"]
    )
    assert records[HOME]["origins"] == doc["journal"]["origin_count"]
    for receiver, rec in records.items():
        assert rec["journal_sha256"] == pin(str(receiver) + ".npz")
        assert rec["histogram_sha256"] == pin(str(receiver) + ".tsv.gz")
    assert exchanges["columns"] == [
        "receiver",
        "origin",
        "local_record",
        "ingress",
        "initial_load",
    ]
    table = {(a, b): (i, p, q) for a, b, i, p, q in exchanges["rows"]}
    assert len(exchanges["rows"]) == len(table) == 49
    for a in OBSERVERS:
        for b in OBSERVERS:
            stamp, ingress, load = table[a, b]
            assert (stamp == 0) == (ingress == 3) == (a == b)
            assert (
                stamp == table[b, a][0] and 0 <= stamp <= records[a]["productive_ticks"]
            )
            assert load == table[b, b][2] and load in (0, 1, 2)
            assert 0 <= ingress <= 3
            for c in OBSERVERS:
                assert stamp <= table[a, c][0] + table[c, b][0]
    return table
