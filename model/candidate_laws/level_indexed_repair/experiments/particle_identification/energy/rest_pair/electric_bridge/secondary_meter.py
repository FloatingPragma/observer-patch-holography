"""Cross-check the weighed sites on two independently archived signed instruments."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
READ = run_path(str(HERE / "read.py"))
PARTICLE = HERE.parents[2]
B, D, INNER, N, X, Y, Z = [READ[k] for k in ("B", "D", "INNER", "N", "X", "Y", "Z")]


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    source = PARTICLE / "charge"
    signed = run_path(str(source / "read.py"))
    archive = READ["load"](source / "books.json.gz")
    q, _ = signed["calibrate"](archive)
    names = (B, D, INNER, N, X, Y, Z)
    assert tuple(q.get(u, 0) for u in names) == (2, 2, 0, 0, 2, 0, 1)
    for panel in READ["load"](HERE / "books.json.gz").values():
        for u in names:
            faces = panel["charts"][str(u)][0]
            for roster in archive["rosters"]:
                if str(u) in roster:
                    assert faces == roster[str(u)][0]
        capture = panel["guide"]["flight"]["inbound"]
        edges = READ["paid"](capture, {int(u): c for u, c in panel["charts"].items()})
        assert (
            sum((q.get(u, 0) - q.get(v, 0)) * n for (u, v), n in edges.items()) % 3 == 0
        )
    assert (q[X] + q.get(Y, 0) + q[Z]) % 3 == 0
    assert q.get(N, 0) != q[D] and (2 * q[B] - q[D]) % 3 == 2
    print("Modulo three: D=2, N=0, B=2; X,Y,Z=2,0,1. The unit references disagree.")

    opt = PARTICLE / "photon/charged_target/converted_pair"
    hand = run_path(str(opt / "first_handoff_read.py"))
    ext = hand["EXT"]
    assert (ext["K"], ext["R"], ext["L"]) == (D, N, INNER)
    at = hand["calibration"]()
    # All values are affine in the gain a at I. Two distinct gains fix that
    # affine family. The third directly checks the equal-reference solution.
    for a in (F(0), F(21), F(63, 4)):
        h = at(a)
        assert (h[D], h[N]) == (a / 3, 21 - a)
        assert (h[D] == h[N]) == (a == F(63, 4))
    assert at(F(63, 4))[D] == F(21, 4) and (F(63, 4) - 6) % 9 != 0
    print("Optical gains 3D+N=21. D=N requires its a=63/4, D=N=21/4.")


if __name__ == "__main__":
    main()
