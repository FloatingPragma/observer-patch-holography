# A fourth moment using one mark per path

**At one sweep the same ordered two-point readings permit a fourth moment of
5/16 or a Gaussian prediction of 13/8.** Two local presence filters give a
joint rate of 5/1024 on the first realization, including failures. Its
ordered moments do become Gaussian under independent angular averaging.

[Four terminal settings](screen_return.md) · [Calculation](paired_moment.py) ·
[Rates](paired_moment.json) · [Independent checks](test_paired_moment.py) ·
[Sequences](field_sequence.md)

## 2a · What is compared

Keep the two prepared open paths of 3,088 sites, neutral label 4 in
vacancies, zero field, matched origins and two continuing writes per sweep.
Each path has a parked side reference r and a spare as in the single-mark
reader. On the one-mark space choose
\(X_f=|r\rangle\langle f|+|f\rangle\langle r|\), with f a real unit
profile on the four central taps. For a single tap this exchanges the
reference and tap and scores zero on outside marks. This is an explicit
choice of operator extension. Use \(J=X_E\otimes X_D\) with
\(E=(1,1,0,0)/\sqrt2\), \(D=(1,1,-1,-1)/2\).
The reference for the moments is \(\Omega=|rr\rangle\).

Let U be the path sweep with the reference idle, and
\(v_n=U^{-n}E\otimes U^{-n}D\). On the space generated from Ω, J at n
takes Ω to \(v_n\) and a path-pair vector u to \(\langle v_n,u\rangle\Omega\).
This proves, in the written operator order,

\[
 \langle J_i J_j\rangle=W_{i-j},\qquad
 \langle J_{i_1}\cdots J_{i_{2p}}\rangle
 =\prod_{b=1}^{p} W_{i_{2b-1}-i_{2b}}.
\]

Odd words vanish. The [measured transfer](screen_return.json) gives
\(W_1=-1/4-i/2\). Thus the squared norm of \(J_n J_0\Omega\) is
\(|W_n|^2\). Wick pairing for the same covariance gives \(1+2|W_n|^2\).
Even at n=0 the alternatives give 1 and 3. The
[unrestricted colour flips](../row_28/current_field.md) give 5 there
because a second mark can be created.

## A terminal test of this particular word

All sites below are local indices 0…7 starting at path site 1540.
Each guide starts with one mark at 1. Equivalently route the parked
reference there by full swaps before preparation. Every adjacent full
swap costs two turns. Only the unmonitored sweep interval counts toward n.

* Turn 12, then 01 and 23 together. The amplitudes on 0…3 are
  \((1,-i,1,i)/2\). For E require sites 1,3 empty. Route 0,2 to 2,3.
  The resulting vector is \(E/\sqrt2\) on sites 2…5.
* For D require 0,2 empty instead. Move 3 to 5. Apply that same
  two-step sequence on both groups 0…3 and 4…7. Require 1,3,5,7 empty.
  Route 0,2,4,6 to 2,3,4,5. This gives \(-iD/2\).
* Wait n sweeps. On each path take the adjoint filter by reversing the
  program, retaining each empty-site condition, replacing each single
  turn with three turns and each swap with itself. Require final presence
  at 1. If any condition fails the trial scores zero. Record one only
  for joint success on the two paths.

The unnormalized transfer on each path is the return amplitude times
the preparation probability, 1/2 or 1/4. Thus joint success has probability
\(p_n=|W_n|^2/64\). The held calibration \(p_0=1/64\) falls to 1/512
if both prepared positions are read and forgotten before reversal.
The [replay](test_paired_moment.py) checks the full exchange generators
through sweep four and the normalized rates against all 771 reconstructed
two-point products. These are computed probabilities. Absolute error ε on
the one-sweep joint rate costs \(64\epsilon\) on the score with exact
filter calibration.

This realizes the stated norm on the specified preparation by filters
on the same trial. It requires coherent survival of the alternatives left
by each empty answer and controlled appointments. It does not provide a
general projective measurement of \(X_f\). The Gaussian number is a
prediction for the ordered **moment**. To compare another detector's
clicks with it one must establish its own coupling to that same moment.
It is not a photon coincidence calibration.

## 2b · Which limit is Gaussian?

For independent pairs with the same times and common nonnegative weights
summing to one, the field is the sum with coefficients \(\sqrt{w_j}\).
Its folded fourth moment is exactly
\[
 1+2|W_n|^2-(1+|W_n|^2)\sum_j w_j^2.
\]
Only the all-on-one-pair terms differ from Wick pairing.

More generally take the [smooth directional tests](../row_28/current_field.md)
with their stated normalization and increase the guide horizon to cover
them. For real coefficients f, the norm of \(\sum_n f_n J_n\) on the
generated space equals \(\|\sum_n f_n v_n\|\). Its square is the measured
covariance quadratic form. This stays bounded uniformly in direction for
each fixed smooth test by the one-channel limit there. Hence all fixed
ordered words on a single pair are uniformly bounded. In the expansion
over independent directions, singleton blocks vanish. A block of size
\(k>2\) costs at most a fixed constant times
\(\sum_j w_j^{k/2}\le(\max_j w_j)^{k/2-1}\). Repeated labels in an
otherwise paired sum cost \(O(\max_j w_j)\). Thus **maximal weight
tending to zero suffices** for Wick factorization in this realization.
Angular convergence to the prescribed measure is still needed to get the
target spatial covariance. This argument gives no universal scaling rule
for the unrestricted flip operator, correlated copies or physical light.

Run from the research repository root with
`.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.consensus.paired_moment`.
