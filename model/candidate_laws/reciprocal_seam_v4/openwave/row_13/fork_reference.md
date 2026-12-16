# A neutral reference turns a hidden phase into a charge return

**X distinguishes two launches by .07705471 at its fourth write.** An
independent fair, unrecorded choice of reference at Y removes the
distinction for every charge and exchange-sign history.

[Probabilities](fork_reference.json) · [Replay](fork_reference.py) ·
[Checks](test_fork_reference.py) · [Neutral ambiguity](neutral_decoder.md)

## 2a · What X records

Use the [registered fork](../row_26/probe_guide.py) at entry 1235, Level
202 r13952, release `20261203-electric-seams-v1`, seed 2026120202 shot
zero, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The archive supplies holders and priorities. The following rates are
predictions for fresh trials.

On seats 1…6 let S be the uniform coherent sum of the 20 placements of
three neutral uppers (4) and three vacancies (0), normalized. Write
D = (2n₂−1)S with n₂ the upper indicator at 1370901768. Supply
ψ± = (S ± iD)/√2. Equivalently multiply the amplitudes with 4 at seat 2
by ±i, up to an overall phase. Both launches have identical word
probabilities. Supply one +1/3 colour at X (1370899760), the
[parked balance](../row_27/visitor_balance.md), fresh zero active fields
and an independent **known vacancy** at Y (1370901771).

Match continuing records from release, counting waits. Repeat
(45,3X,2Y), (56,23), (34,12). At write four X asks for positive
charge. On separate copies X also asks after write one, forgetting the
answer. Include every attempt.

| Reference at Y | + | − | With earlier question, either launch |
|---|---:|---:|---:|
| Vacancy | .28734120 | .21028650 | .31250373 |
| Upper | .21028650 | .28734120 | .31250373 |
| Fair, hidden | .24881385 | .24881385 | .31250373 |

With 32,768 independent attempts per rate, all 12 errors are at most
.014 except with probability ≤24 exp(−2·32768·.014²) < .000064 under
ideal calibration. The difference intervals for zero and .07705 are
disjoint. A matched hidden vacancy fraction f multiplies the contrast by
2f−1. A retained coin allows separate comparisons.

## 1 · Why a reference matters

Interchanging 0 and 4 everywhere swaps ψ+ and ψ− and leaves all turns,
electric phases, charge questions and swap-sign instruments unchanged.
Without Y, or with fair hidden Y, every such history therefore agrees,
including adaptive repeats. More generally, the induced six-seat
effects commute with collective neutral rotations. Each swap and each
charge operation commutes with them, X is a colour, and the fair Y
input is the neutral identity divided by two. Thus an effect preserves
the all-vacant ray by neutral number, and also every common rotation of
that ray. Projection to three uppers shows it preserves S. No such
history sees coherence between S and any orthogonal direction in this
sector. The rotations here are algebraic symmetries on the sum of stock
sectors. No rotation between different total inventories is required.

With Y vacant, set χ = 1/108, g = π/4, w² = g² + (χ/2)². The tree's
electric price is χ times the visitor's link distance from X. In a
contact at prices 0 and χ write a for lower-price stay amplitude and
b = i exp(−i(g+χ/2)) g sin(w)/w for hop amplitude. Put p = |b|² = 1−|a|².
Through write three each final visitor location has one path with
neutral-independent probability. The first X return has two paths.

* Stay at X, or visit 3 and stay there twice before returning. The two
  stays at 3 each contribute an extra exp(−iχ) relative to a.
* Let T = ((1−i)I+(1+i)Swap)/2, φ = T₂ᵧ(ψ± ⊗ vacancy).
  After removing common neutral turns, the X amplitudes are
  a² T₃₄ T₂₃ φ and a² d φ, d = b² exp(−2iχ) = ip exp(−3iχ).
  The initial 45 fixes ψ±. The intervening 56 commutes with 23 and 34,
  and 12 commutes with 34. The final 45 and 2Y are also common.
* Since T₃₄ fixes φ, their neutral overlap is
  r = (1+i)/2 + (1−i)⟨Swap₂₃⟩φ/2. The two swap means are 60/80 and
  12/80 by [integer summation](test_fork_reference.py). The earlier
  question gives (1−p)²(1+p²). Omitting it adds 2(1−p)² Re(dr).
  Subtracting the two unmarked rates gives exactly
  (3/5)p(1−p)²[cos(3χ)+sin(3χ)].

**Scope.** A known vacancy or known upper requires independently prepared
stock or a calibrated label record. Zero charge alone cannot certify
either. The ± comparison keeps inventory fixed. Changing Y between
controls exchanges stock with a supplier, which can park the complementary
label off the active guide. The coherent launch and its phase are
supplied. A sharp word record would erase the signal. This detects a
neutral coherence via the sole visitor's charge on this fork. It does
not track an individual neutral, calibrate proper time, or establish a
binding or mass result on the [full N and P releases](neutral_window.md).

From RER run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_13.fork_reference`.
