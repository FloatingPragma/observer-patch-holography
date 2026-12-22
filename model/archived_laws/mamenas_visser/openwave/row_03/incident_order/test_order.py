import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.incident_order import __main__ as study


def test_each_interval_bound_covers_the_native_unconditioned_map():
    saved = json.loads(Path(study.RECEIPT).read_text())
    s = np.sqrt(saved["booking"]["squared_contrast_numerator"] / study.SHOTS)
    identity = np.eye(3).ravel()
    depolarize = np.outer(identity, identity) / 3
    assert len(study.EDGES) == 10 and len({tuple(sorted(e)) for e in study.EDGES}) == 5
    for sector, row in enumerate(saved["sectors"]):
        block = slice(3 * sector, 3 * sector + 3)
        gates = [law.seam_kraus(edge, s)[sector][block, block] for edge in study.EDGES]
        averaged = np.mean([np.kron(u, u.conj()) for u in gates], axis=0)
        for n, upper in row["frobenius_upper_bounds"].items():
            assert np.linalg.norm(np.linalg.matrix_power(averaged, int(n)) - depolarize) < upper
        assert row["frobenius_upper_bounds"]["256"] < 1
        assert row["isotropic"]["1024"]["linear_yes_no"][0] == pytest.approx(1 / 3, abs=2e-6)
        # On the same local service clock the changed law admits an undamped return.
        g = row["radians_per_visit"]
        for n in study.VISITS:
            radial = row["radial_control"][str(n)]["linear_yes_no"]
            assert radial[0] == pytest.approx(np.cos(n * g)**2, abs=6e-8)
            for arm in ("isotropic", "repeated_order", "radial_control"):
                for outcomes in row[arm][str(n)].values():
                    assert min(outcomes) >= 0 and sum(outcomes) == pytest.approx(1, abs=1e-10)


def test_replay_checks_the_saved_evidence_without_replacing_it(tmp_path, monkeypatch):
    saved = tmp_path / "results.json"
    saved.write_text("{}\n")
    monkeypatch.setattr(study, "RECEIPT", saved)
    monkeypatch.setattr("sys.argv", ["incident_order", "--check"])
    with pytest.raises(SystemExit, match="mismatch"):
        study.main()
    assert saved.read_text() == "{}\n"
