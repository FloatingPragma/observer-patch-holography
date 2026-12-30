"""Check the full Level 202 chart and bound the causal inputs to the two pilots."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "pilot_runs.py"))
PROOF = run_path(str(HERE / "robust.py"))


def check():
    a = LAB["prepare"](31000, 3, "both")
    chart, _ = PROOF["load"]()
    assert chart == {h: a.near[h].tolist() for h in range(a.sink) if a.active[h]}
    peers = run_path(str(HERE.parents[7] / "particle_identification/sphere202.py"))["peers"]

    def address(h):
        return 2 * a.names[h // 2] + h % 2

    domain = {0, 10}
    for _ in range(8):
        domain |= {v for h in domain for v in chart[h]}
    assert len({address(h) for h in domain}) == len(domain) == 162
    for h in domain:
        assert a.names[h // 2] % 257 != 139
        assert peers(address(h)) == tuple(address(v) for v in chart[h])
    assert address(0) == 0 and address(10) == 2**405 + 6
    print(len(domain), "working registers and all ordered doors match the complete chart")
    print("Other reader", address(10))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
