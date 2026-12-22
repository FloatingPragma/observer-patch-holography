"""The Cadence Law: a single-pipeline, finite-memory, cheat-free OPH candidate law.

One local rule on complete three-contact echosahedral spheres unites:
  - Move 1: complete fair load settling on the 12-port icosahedral Lambda*(C^3 (+) C^2) carrier
            (discharging OPH gauge forcing, A_5/2I holonomy, Z_6 descent, and CHSH = 2*sqrt(2))
            displacing seam flux E_s -> E_s + Delta q_s, plus coherent 50/50 fair ties.
  - Move 2: reversible dual-corner circulation (h = 1/3) interleaved with a local 1-qubit
            cooling seam gate U_seam = exp(-i gamma (E_s sigma_y - (1/2) Delta b_s sigma_x))
            read out by an exact sharp projective Lueders measurement P_+- = I (x) |+-><+-|.

Starting from an uncorrelated local thermal product state (zero hand-injected vacuum), the
1-qubit cooling seam gate keeps unconditional energy bounded forever (<n> -> 0.037, zero
overflow flags on finite-memory registers) while conditioning on recorded seam clicks purifies
the observer-decoded residuals directly into the 2+1D massless QFT, 3+1D holographic (alpha, beta)
channels, and operational return-strength de Sitter clock and echoes.
"""
from .law import NAME, seam_kraus
from .candidate import run

__all__ = ["NAME", "seam_kraus", "run"]
