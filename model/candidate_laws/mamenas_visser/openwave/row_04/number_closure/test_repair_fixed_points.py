import json

import pytest

from model.candidate_laws.mamenas_visser.openwave.row_04.number_closure import repair_fixed_points as experiment


def test_original_repair_source_and_all_contacts():
    receipt = experiment.run()
    assert receipt == json.loads((experiment.HERE / "repair_fixed_points.json").read_bytes())
    assert receipt["word_census_by_disagreeing_edges"]["5"] == 24
    assert receipt["checked_seam_and_stock_settings"] == 240


@pytest.mark.parametrize("reads", [(1, 2/3), (.75, 5/9), (1, float("nan"))])
def test_marginals_and_wrong_joint_returns_are_insufficient(reads):
    with pytest.raises(AssertionError):
        experiment.certify(reads)


@pytest.mark.parametrize("damage", ["forward_probability", "reverse_count", "reverse_setting", "denominator"])
def test_original_counts_and_born_laws_must_agree(damage):
    repair = json.loads(experiment.REPAIR.read_bytes())
    catalogue = json.loads(experiment.CATALOGUE.read_bytes())
    if damage == "forward_probability":
        repair["repair"]["opposite_sectors"]["paired_sector_records_after"][1]["born_probability"] = 0
    elif damage == "reverse_count":
        catalogue["position_transfer"]["mamenas_visser_record"]["01"]["count"] = 1
    elif damage == "reverse_setting":
        catalogue["position_transfer"]["mamenas_visser_contrast_squared"] = "1/2"
    else:
        repair["shots_per_cohort"] -= 1
    with pytest.raises(ValueError):
        experiment.repair_calibration(repair, catalogue)


def _center_evidence(monkeypatch, change):
    """Alter evidence in memory with consistent checksums to challenge its source joins."""
    from hashlib import sha256
    from pathlib import Path

    folder = experiment.HERE.parents[1] / "submission_readiness/new_material/archive_data"
    paths = {name: folder / name for name in ("center.records.json", "center.clock.json", "archive.sha256")}
    archive = json.loads(paths["center.records.json"].read_bytes())
    clock = json.loads(paths["center.clock.json"].read_bytes())
    manifest = paths["archive.sha256"].read_text()
    change(archive, clock)
    payloads = {paths["center.records.json"]: json.dumps(archive).encode(),
                paths["center.clock.json"]: json.dumps(clock).encode()}
    lines = []
    for line in manifest.splitlines():
        digest, name = line.split("  ", 1)
        if name in paths and paths[name] in payloads:
            digest = sha256(payloads[paths[name]]).hexdigest()
        lines.append(f"{digest}  {name}")
    manifest = "\n".join(lines) + "\n"
    read_bytes, read_text = Path.read_bytes, Path.read_text
    monkeypatch.setattr(Path, "read_bytes", lambda path: payloads[path] if path in payloads else read_bytes(path))
    monkeypatch.setattr(Path, "read_text", lambda path, *args, **kwargs:
                        manifest if path == paths["archive.sha256"] else read_text(path, *args, **kwargs))
    return archive, clock


@pytest.mark.parametrize("damage", [
    "draw_scheme", "arm", "level", "owner", "outside_owner", "preparation", "topology", "source_hashes",
    "negative_port", "boolean_port", "gateway_count", "internal_count", "missing_booking", "invalid_bank",
])
def test_center_rejects_changed_protocol_and_inconsistent_evidence(monkeypatch, damage):
    def change(archive, clock):
        if damage in {"draw_scheme", "arm", "level"}:
            archive["run"][damage] = {"draw_scheme": "one-shot", "arm": "pinch", "level": 201}[damage]
        elif damage == "owner":
            archive["run"]["center"] = "0"
        elif damage == "outside_owner":
            address = str(20 * 4**202)
            archive["run"]["center"] = archive["owners"][0]["owner"] = clock["owner"] = address
        elif damage == "preparation":
            archive["owners"][0]["sector_word"] = clock["sector_word"] = 0
        elif damage == "topology":
            clock["topology_digest"] = "0" * 64
        elif damage == "source_hashes":
            clock["source_array_hashes"]["sign_banks"] = "0" * 64
        elif damage in {"negative_port", "boolean_port"}:
            clock["gateways"][0]["center_port"] = -2 if damage == "negative_port" else True
        elif damage == "gateway_count":
            clock["gateways"][0]["compared_banks"] = 999
        elif damage == "internal_count":
            clock["internal_banks"] = 1
        elif damage == "missing_booking":
            archive["owners"][0]["history"].pop()
        else:
            archive["owners"][0]["history"][0]["sign_banks"][0] = 256

    _center_evidence(monkeypatch, change)
    with pytest.raises(ValueError):
        experiment.center_settings()


def test_center_receipt_binds_clock_bytes(monkeypatch):
    original = experiment.center_settings()
    _center_evidence(monkeypatch, lambda archive, clock: clock.update(clock_scope="changed clock interpretation"))
    changed = experiment.center_settings()
    assert changed["clock_source_sha256"] != original["clock_source_sha256"]


def test_center_checks_returned_density_beyond_quadratic_purity_tolerance(monkeypatch):
    import numpy as np

    native_channel = experiment.law.channel
    supports = [np.kron(a, b) for a in experiment.law.SECTORS for b in experiment.law.SECTORS]

    def small_sector_reset(operators, density):
        reset = np.zeros_like(density)
        for support in supports:
            first = np.flatnonzero(np.diag(support))[0]
            reset[first, first] = np.trace(support @ density)
        return (1 - 1e-6) * native_channel(operators, density) + 1e-6 * reset

    support = supports[0]
    sample = small_sector_reset((np.eye(36),), support / 9)
    experiment.certify(experiment.pair_reads(sample, support))
    monkeypatch.setattr(experiment.law, "channel", small_sector_reset)
    with pytest.raises(AssertionError):
        experiment.center_settings()
