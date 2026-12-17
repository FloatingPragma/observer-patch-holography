"""Check both archive bindings, the six ports and the readings in Collider."""

import argparse
import importlib.util
import json
from pathlib import Path

import numpy as np

from ..conformal_path.receiver import bind
from .echo import PATH

HERE = Path(__file__).resolve().parent


def check(folder, mounted):
    spec = importlib.util.spec_from_file_location("paired_pulse", folder / "run.py")
    run = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(run)
    raw = (HERE / "pulses.json").read_bytes()
    assert raw == (folder / "pulses.json").read_bytes()
    obs = json.loads(raw)
    wiring = run.wiring()
    source = bind(wiring, mounted)
    for key, label in [
        ("archive", "archive_sha256"),
        ("release", "release"),
        ("mounted_manifest", "manifest_sha256"),
    ]:
        if key in source:
            assert source[key] == obs["source"][label]
    c = run.chart.build(run.chart.load_wiring(wiring))
    for item, pos in zip(obs["stations"], list(run.patches(c))[:4], strict=True):
        assert list(pos)[:3] == item["faces"]
        assert [run.owner(c, i) for i in item["faces"]] == item["owners"]
        assert c.hops[item["owners"]].tolist() == item["home_versions_at_0"]
    boundary = []
    for i in PATH:
        assert c.member[i] and set(c.face[3 * i : 3 * i + 3]) == {105}
        ports, seams, _ = c.outward(i)
        assert c.bridge[seams].all() and not c.C[seams].nnz
        vs = c.peers[i, ports]
        assert set(vs) & set(PATH) == {
            j for j in PATH if abs(PATH.index(j) - PATH.index(i)) == 1
        }
        boundary.extend((i, int(j)) for j in vs if j not in PATH)
    assert boundary == [(483, 482)]
    # Same free field step. An electric perturbation beside the bridge
    # is visible on a live seam, and gives one common corner report.
    ports, seams, _ = c.outward(482)
    s = seams[c.peers[482, ports] == 401].item()
    e = np.zeros(c.S)
    e[s] = 1
    b = np.zeros(c.F)
    run.light.Stepper(c).step(e, b)
    np.testing.assert_allclose(e[s] - 1, -16 / 351)
    np.testing.assert_allclose(abs(b[105]), 1 / 39)
    print(
        json.dumps(
            {
                "source": source,
                "outside": boundary,
                "common_face": 105,
                "common_abs_response": abs(b[105]),
                "control": e[s] - 1,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path, help="Path to science/paired_space")
    parser.add_argument("--mounted", action="store_true")
    args = parser.parse_args()
    check(args.collider.resolve(), args.mounted)
