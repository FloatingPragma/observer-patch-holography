"""Match all measured source sequences on the complete Level 1 sphere."""

from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
API = runpy.run_path(str(HERE / "acquire.py"))
SMALL = runpy.run_path(
    str(HERE.parents[1] / "joint/exit_charge/cyclic/levels/acquire.py")
)


def run():
    big = API["LAB"]["RING_LAB"]
    chart, ring, rim, shifts, _ = SMALL["check"]["mounting"]()
    mesh = SMALL["prepare"](1, placement=1, stock=1)
    assert mesh.sink == 160
    mesh = API["replace"](mesh, mask=np.zeros_like(mesh.mask))
    sites = list(ring + rim)
    initial = [(chart[a].index(b) + 1) % 3 for a, b in zip(ring, rim, strict=True)]
    for i, (a, b) in enumerate(zip(ring, rim, strict=True)):
        old = big["sphere"].chart(big["RIM"][i])
        old_in = old.index(big["RING"][i])
        new_in = chart[b].index(a)
        outside = [chart[b][(k - old_in + new_in) % 3] for k in range(3) if k != old_in]
        sites.extend(outside)
        initial.append((chart[b].index(outside[0]) + 1) % 3)
    assert len(set(sites)) == 24
    roster = {
        u: [list(chart[u]), [int(v) for v in mesh.priority[u] if v >= 0]] for u in sites
    }
    return API["run_campaign"](
        SMALL["Settlement"], mesh, {u: u for u in sites}, sites, roster, initial
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    API["write_or_check"]("small.json.gz", run(), bool(sys.argv[1:]))
    print("The 80-home Level 1 campaign reproduces on the complete sphere.")
