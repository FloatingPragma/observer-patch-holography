"""Planted terms through the static comparison of outcome_law.py: can the comparison of its part 1 fail?

From the RER root (about one minute):

    python3 -B model/candidate_laws/reciprocal_seam/openwave/experiments/mirror_birth/planted_terms.py

The comparison itself (the analyzer menu, spectral, reflect, joint_law and compare) is imported from
outcome_law.py: mirror x and mirror y, 36 x 36 analyzers, the readers sharp, matter (seam unread) and connected
(pair-and-link meter). Preparation: double at A, vacancy at B, seam ends kept. No plant is a part of the law.

P0  no plant (must give 0 differences)
P1  a term of fixed sense in both arms: the real rotation R_y(pi/3) = [[c, -s], [s, c]] (c = sqrt3/2, s = 1/2) of
    B's held half after the birth, not reflected. Mirror x reflects the weak y axis into itself, so it reverses
    this rotation; mirror y reverses the y axis, so it keeps it.
P1r the same term with its mirror copy in the mirror arm (R_y(-pi/3) for mirror x, R_y(pi/3) for mirror y)
P2  a phase i on the coin-1 (lower at A, upper at B) term only
P3  a mislabelled mirror arm: the images of port-frame analyzers 1 and 5 exchanged, no plant
Writes planted-terms.json beside this file.
"""
import sys

sys.dont_write_bytecode = True
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as C  # noqa: E402
import outcome_law as O  # noqa: E402
from common import KR, UP, Cx  # noqa: E402

c3, half = C.T3 / 2, KR.one / 2
ROT = {"+": [[Cx(c3), Cx(-half)], [Cx(half), Cx(c3)]], "-": [[Cx(c3), Cx(half)], [Cx(-half), Cx(c3)]]}


def rotate_B(terms, U):
    out = []
    for a, b, f, amp, collar in terms:
        for k in (0, 1):
            if not U[k][b - UP].is_zero():
                out.append((a, UP + k, f, amp * U[k][b - UP], collar))
    return out


def coin1_phase(terms):
    out = []
    for a, b, f, amp, collar in terms:
        if collar[0] == 1 and (a, b) == (C.DOWN, C.UP):
            amp = amp * Cx(0, 1)
        out.append((a, b, f, amp, collar))
    return out


def run(name, native_terms, mirror_terms, swap_images=None):
    g, colour, weak = O.CODE_MAP[name]
    menu = O.analyzer_menu()
    nat = [{lam: O.weak_block(P) for lam, P in O.spectral(B).items()} for _, B in menu]
    mir = [{lam: O.weak_block(P) for lam, P in O.spectral(O.reflect(B, colour, weak)).items()} for _, B in menu]
    if swap_images:
        i, j = (24 + p for p in swap_images)
        mir[i], mir[j] = mir[j], mir[i]
    bank = O.Bank()
    bank.terms["n"], bank.terms["m"] = native_terms, mirror_terms
    un, um = [bank.add(b) for b in nat], [bank.add(b) for b in mir]
    out = {}
    for mode in ("sharp", "matter", "connected"):
        n = d = 0
        for a in range(36):
            for b in range(36):
                nn, dd = O.compare(bank.law("n", mode, un[a], un[b]), bank.law("m", mode, um[a], um[b]))
                n += nn
                d += dd
        out[mode] = {"entries": n, "entries_that_differ": d}
    return out


birth = O.birth("DV")
result = {**C.header([C.LAW, C.STRICT_WRITE, C.CARRIER, C.FRAMES, C.PULSE_SOURCE], local=("outcome_law.py",)),
          "preparation": "double at A, vacancy at B, ends kept",
          "readers": {"sharp": "the seam flux is read", "matter": "the seam is unread",
                      "connected": "pair-and-link meter, as modelled by this test"}}
for name in ("mirror x", "mirror y"):
    keep = "+" if name == "mirror y" else "-"
    result[name] = {
        "P0_no_plant": run(name, birth, birth),
        "P1_term_R_y(pi/3)_on_B_same_in_both_arms": run(name, rotate_B(birth, ROT["+"]), rotate_B(birth, ROT["+"])),
        "P1r_mirror_arm_carries_the_reflected_term": run(name, rotate_B(birth, ROT["+"]), rotate_B(birth, ROT[keep])),
        "P2_phase_i_on_the_coin_1_lower_upper_term": run(name, coin1_phase(birth), coin1_phase(birth)),
        "P3_images_of_port_frame_1_and_5_exchanged": run(name, birth, birth, swap_images=(1, 5)),
    }
C.write("planted-terms.json", result)
print(C.compact({k: v for k, v in result.items() if k != "inputs_sha256"}))
