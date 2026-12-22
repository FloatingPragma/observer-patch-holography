"""Recompute every transcript from the two archived source receipts using plain Python."""

import cmath
from collections import defaultdict
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
FAMILY = ROOT / "model/experiments/mamenas_visser_family_measurements"


def verify():
    receipt = json.loads((HERE / "results.json").read_bytes())
    for relative, digest in receipt["source_and_code_sha256"].items():
        assert sha256((ROOT / relative).read_bytes()).hexdigest() == digest, relative
    cyclic = json.loads((FAMILY / "electron_prediction/cyclic_service/results.json").read_bytes())
    source = json.loads((FAMILY / "family_hypotheses/charged_leptons/results.json").read_bytes())
    omega, returns = {}, {}
    for chart in ("L12", "L13"):
        record = source["readings"][chart]
        connections = record["extended_conservation"]["resonant_connections"]
        assert [b for a, b in connections if a == [2, 0]] == [[1, 259]]
        omega[chart] = record["neutral_menu_including_vacuum"][259]
        assert len(record["neutral_menu_including_vacuum"]) == 260
        values = cyclic["runs"][chart]["meshes"]["64"]["ideal_return_eigenvalues_re_im"]
        returns[chart] = [complex(*pair) for pair in values]
    theta = 0.04 / math.sqrt(259) / 64
    c, s = math.cos(theta), -1j * math.sin(theta)

    @lru_cache(maxsize=None)
    def evolve(donor, chart, tag, bath, exposure, broadened):
        """Update two amplitudes one booking at a time; accumulate every lost flux."""
        z = returns[chart]
        eligible = (tag, bath) in [(2, 0), (1, 259)]
        if not eligible or (donor != chart and not broadened):
            kept = abs(z[tag])**(2*64*exposure)
            return [(f"K{tag}", bath, kept), (f"R{tag}", bath, 1-kept)]
        if broadened:
            assert 0 < abs(omega[chart]-omega[donor]) < 1/8192
        a, b = ((1, 0) if tag == 2 else (0, 1))
        fa, fb = z[2], z[1] * cmath.exp(-1j * omega[donor]/64)
        lost_a, lost_b = 0.0, 0.0
        for _ in range(64*exposure):
            lost_a += (1-abs(fa)**2)*abs(a)**2
            lost_b += (1-abs(fb)**2)*abs(b)**2
            a, b = c*fa*a + s*fb*b, s*fa*a + c*fb*b
        return [("K2", 0, abs(a)**2), ("K1", 259, abs(b)**2),
                ("R2", 0, lost_a), ("R1", 259, lost_b)]

    worst, count = 0.0, 0
    for name, panel in receipt["panels"].items():
        donor, first, second, exposure, arm = name.split("/")
        expected = defaultdict(float)

        def visit(i, tape, mode, probability):
            if i == 3 or (tape and tape[-1].startswith("R")):
                key = " ".join(tape + ["-"]*(3-i) + [str(mode)])
                expected[key] += probability
                return
            chart = (donor, first, second)[i]
            tag = 2 if i == 0 and arm != "cold" else 1
            if arm == "erase" and i == 1:
                mode = 0
            if arm == "reload" and i == 2:
                mode = 259
            for flag, left, p in evolve(donor, chart, tag, mode, int(exposure),
                                        i > 0 and arm == "broadened"):
                visit(i+1, tape + [flag], left, probability*p)

        visit(0, [], 0, 1.0)
        published = dict(zip(panel["transcripts"], panel["probabilities"], strict=True))
        assert expected.keys() == published.keys(), name
        differences = [abs(expected[k]-published[k]) for k in expected]
        worst = max(worst, *differences)
        count += len(published)
        assert all(sum(run) == receipt["shots_per_bank"] for run in panel["draws_A_B"])
        assert abs(sum(expected.values())-1) < 1e-9
        if arm == "retained":
            assert not any(k.split()[1:3] == ["K2", "K2"] for k in expected)
        if arm == "reload":
            assert any(k.split()[1:3] == ["K2", "K2"] and p > 0.001
                       for k, p in expected.items())
    # The ancestor's published complex returns carry eleven fractional digits.
    assert worst < 4e-6, worst
    return count, worst


if __name__ == "__main__":
    transcripts, error = verify()
    print(f"{transcripts} transcript probabilities independently reproduced. "
          f"Maximum absolute difference {error:.3g}.")
