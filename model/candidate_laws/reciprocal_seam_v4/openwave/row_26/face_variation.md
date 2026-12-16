# A sharp visit reads the sign from two magnetic powers

**2a · After a separate signed calibration, B and K can predict a later
exchange sign using magnetic powers and an earlier electric reading.** Two trials have the same
intermediate electric reading +2 and hop probability .49996645. The
third-write power comparison predicts final odd rates **.50884135**
and **.49705271**. A separate unprobed release gives both.

[Replay](face_variation.py) · [Six trials](face_variation.json) ·
[Checks](test_face_variation.py)

## The observable conjugate to a face weight

Use the [balanced launches](balanced_signal.md), Level 202 r3000,
release `20261203-electric-seams-v1`, seed 2026120202, shot 0, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
These are simulated follow-ups. Start after GA, CD and EH exchange, with
raw magnetic readings zero. For three free field writes let C be oriented
face incidence, A the face weights, X₀=0, ΔXₖ=Eₖ₋₁+jₖ and bₖ=−CXₖ/3.
Hold the measured jumps j fixed on each branch. In units of χ the
[field action](rail_work.md) with the potential evaluated at the right end is

    I = Σₖ [‖ΔXₖ‖² − Σ_f bₖf²/A_f + 2 jₖ·Xₖ₋₁].

The left-end action differs by +Σ_f b₃f²/A_f. Both give the same
interior equations Eₖ=ΔXₖ+CᵀA⁻¹bₖ/3. Varying the right-end action on
solutions gives

    δI = Σ_f D_f δA_f + 2 E₃·δX₃,     D_f = Σₖ bₖf²/A_f².

This follows by collecting ΔX terms at each vertex. D is the explicit
derivative, also the on-shell derivative for fixed endpoints. With
initial data held instead, the last term matters. In fact two solutions
at A and A′ with the same jumps obey the exact identity

    I′−I = Σₖ,f (1/A_f−1/A′_f)bₖf b′ₖf + (E₃+E′₃)·(X′₃−X₃).

Expand each square difference as a sum times a difference and cancel
interior terms by both equations. The check doubles one weight on the
finite replay stencil with prescribed jumps and finds a nonzero endpoint
term on both branches. That mathematical control makes no assumption
that changing a weight would preserve the material releases.

## Compare opposite sides of BK

B (1597177784) and K (1597177787) count two field writes. Read E₂ on
BK in thirds. Park the field, make **one** isolated BK visit and sharply
record the stock and flux. Resume the field once with those charges
held, then stop. Keep both outcomes. Stay leaves the input unchanged.
Hop writes −1, so the raw third magnetic answers on the two incident
faces L,R change by +1/3,−1/3 respectively. No inverse transfer is
assumed possible on that branch. All branch probabilities exceed .4999.

Use the [two-write calibration](balanced_signal.md) on (0,0) to obtain
1/A_L=1/A_R=1. For each face take hop minus stay in the third **squared**
reading, ΔP_f. Earlier powers cancel. Subtract the probe's own square.

    2u = Σ_f A_f ΔD_f − Σ_f 1/(9A_f) = Σ_f (ΔP_f−1/9)/A_f.

Indeed the cross term gives twice the unprobed electric increment
u=(b₃L/A_L−b₃R/A_R)/3. With exact calibration, errors below 1/4 per
conditional power give error below 1/2 in u, sufficient for rounding
on this integer menu. This requires repeatable sharp preparations and
resolved hop labels. An unknown mixture can bias the conditional means.

On fresh copies omit the probe, complete the third field write and the three source returns and
test BK. The returns leave BK unchanged. The [independent DL calibration](contact_transfer.md)
gives d=χ(1/2−E₂−u), ω²=g²+d² and predicted odd rate
1/2−dg(sin ω/ω)². The two trials above are (t,u)=(2,0),(0,−2).
Ignoring the power contrast makes identical predictions for them.

**2b · Scope.** The weight variation is a derivative of a specified
action in the [local field normalization](crossing_action.md). The
observer test changes a current at fixed weights. It establishes no
change of proper area, spacetime stress calibration or clock conversion.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.face_variation`
from the repository root.
