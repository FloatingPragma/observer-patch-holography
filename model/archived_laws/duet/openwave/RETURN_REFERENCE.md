# Predicting work from a probe's own return

**Receiver 6 predicts both payments from phase comparisons alone.**
The predictions agree with 48 circuit bills outside the blank trials.
Four more bills check the blanks against themselves.
The receiver needs a blank for each probe orientation, a calibrated
phase magnitude and the prescribed routes. The decoder gets neither
sign, the contact settings nor any payment. These are conditional
instrument predictions. The rare matches have probabilities between
about $5.7\times10^{-141}$ and $1.94\times10^{-96}$ per opening.

[Calculation](return_reference.py) · [Receipt](return_reference.json)
· [Preparations and walk](RIM_PHASE.md).

## 2a · The receiver's test

Why does reversing the probe change its bills while its response to
a distant writer keeps the same phase? Compare two references, a
forward tick at the launch and the phase that the probe acquires when
it returns over a contact it has just crossed.

On L0 use the seven [rim preparations](RIM_PHASE.md), both signs of
each writer and both probe signs $t$. Launch the real ray
$(e_0+e_3)/\sqrt2$ at 15. After the common face question and before
the 22 moves, form a table from four repeated preparations.

* **Rows.** In the second row only, include a load question on
  6–15 at setting 0. Home 6 waits and 15 is ready. This adds one
  tick at 15 without a transfer or turn.
* **Columns.** At 10–15 use four ready comparisons. In the first
  column transfer half a unit of reserve from 15 to 10 and back
  twice. In the second, follow the probe holding at 15, moving to 10,
  holding at 10 and returning to 15. On each move keep work 3 and
  phase 4 at the newly single home. The moving settings depend on
  the sign. Select the specified movements from ordinary offers.
  Both columns restore the loads, edge and prices before the walk.

Complete the walk in either direction and cancel at 6–15. In either
row this stop is ready tick 2 at 6. It is question 2 or 3 there and
tick 8 or 9 at 15, respectively. Successive selected events share a
home through the final answer. The calculation sums disjoint offers
and terminal work outcomes as in [the rim calculation](rim_phase.py).
Each cell is the conditional contrast $P_6(0)-P_6(3)$. The receipt
includes the probability of each match. Different settings have
different selection rates. No frequency sample is claimed.

For example, after the positive writer's face rewrite the forward
tables are

| Probe used for the audit | Extra tick at 15 | Reserve | Return |
|---|---:|---:|---:|
| − | 0 | .051262 | .039124 |
| − | 1 | .052329 | .043163 |
| + | 0 | −.023310 | −.026351 |
| + | 1 | −.023410 | −.023862 |

## 1 · Why the probe supplies a signed reference

Write $\theta$ for the positive link angle measured in the
[separate return calibration](RETURN_CALIBRATION.md). The
[axial cancellation](CENTRAL.md) works at 10–15 for either sign.
The two adjacent turns on each leg undo each other on the moving
hand. Port 1 preserves every score. Its turns commute with the
ready filters, and price differences contribute only scalars to
these filters. The other hand starts in $e_4$ and returns to this
ray at each move. The 15→10 crossing adds $t$ to the edge at its
lower address. A previous edge value cancels between traversals.
The remaining relative factor on the doublet is

$$u_t=\exp(-it\theta).$$

Let $Z$ be the complex interference amplitude in the first cell and
$\delta=\beta\gamma$ the forward clock step. The extra tick acts
before any mixing. It multiplies the amplitude by a positive factor
$k$ times $\exp(-i\delta)$. The factor is the same in both columns
because the extra phase preserves both block norms. Hence

$$
M=\begin{pmatrix}
\Re Z & \Re (Zu_t)\\
k\Re(Ze^{-i\delta}) & k\Re(Ze^{-i\delta}u_t)
\end{pmatrix},\qquad
\det M=-t k|Z|^2\sin\theta\sin\delta.
$$

Thus the receiver pairs each table with its blank using just
the determinant sign. With the stated clock and link conventions
it also reads $t=-\operatorname{sign}(\det M)$. Reversing both
rows everywhere reverses that label and preserves the work.
The [Lean check](DetectorReadings.lean) proves the determinant,
its sign and the recovery of the second quadrature below from
these table entries. The instrument and the walks are checked
separately in Python.

## 2a · From contrasts to work

For each direction form a complex number from the first row alone.

$$
F(M)=M_{00}+i\frac{M_{01}-M_{00}\cos\theta}{\sin\theta}.
$$

It equals $\Re Z+it\Im Z$. Compare the walks with their
corresponding blanks $B_\pm$. If $c$ counts oriented moves
and $e$ is the writer's trail, put $x=-c^\mathsf{T}e$. The
[fixed path phase identity](../../../../Lean/Screen/HolonomyInterference.lean#L121)
applies after removing the probe's own writes with the blank.
The last link can also carry an unknown phase. Taking the second
ratio cancels that common terminal factor.

$$
\frac{F(M_+)/F(B_+)}{F(M_-)/F(B_-)}=\exp(2i\theta\,t x).
$$

Choose the nearest phase for an integer $n$ from −15 to 15.
The [two funded walks](RIM_PHASE.md) bound this range at opening
price 30 and reserve floor 3. The edge work telescopes, since on
each leg the only price change is the shared edge debit.

$$
W_d=\|e-tdc\|^2-\|e\|^2=24+2dn,\qquad n=tx,\qquad d=\pm1.
$$

Only the 22 crossing bills enter the check. The receiver gets
$24=c^\mathsf{T}c$ from the route. It never uses the value of $e$.
A unit of work and the quadratic pricing rule are supplied.

| Positive writer or control | $x$ | Forward and reverse bills for $t=-1$ | Bills for $t=+1$ |
|---|---:|---:|---:|
| Blank | 0 | 24, 24 | 24, 24 |
| Short, cancelled | −2 | 28, 20 | 20, 28 |
| Live, transported | −2 | 28, 20 | 20, 28 |
| Placed at 13 | 0 | 24, 24 | 24, 24 |
| Detour | 4 | 16, 32 | 32, 16 |
| Return to origin | 6 | 12, 36 | 36, 12 |
| Face rewrite | 10 | 4, 44 | 44, 4 |

**Independent magnitude check.** Use the first Short forward table
and its matched blank. The two rows of the blank are independent real
functionals acting on the complex basis $(1,u_t)$. The writer
multiplies both basis vectors by a common phase. Consequently
$D=B_+^{-1}M_+$ represents multiplication by some $a+b u_t$.
Since $u_t^2=2u_t\cos\theta-1$, its columns are $(a,b)$ and
$(-b,a+2b\cos\theta)$. Here $|b|>0.1$. Thus
$\arccos[(D_{11}-D_{00})/(2D_{10})]=0.27777778$ radians, agreeing
with the separate calibration within $10^{-10}$. Using that angle
gives the same bills. A zero phase difference would leave $b=0$
and could not calibrate this way.

**Resolution.** At the independent angle calibration, suppose
each contrast has absolute error at most $\epsilon=10^{-6}$.
The least absolute determinant exceeds $3.09\times10^{-5}$,
larger than $4\epsilon+2\epsilon^2$. The error in $F$ is at
most $\epsilon/\sin(\theta/2)$ and its smallest modulus exceeds
.02737. Four phase errors together cost less than .00106 radians,
versus .17207 minimum spacing. These bounds hold at fixed
calibration. Fitting an angle to noisy tables would require
propagating its additional uncertainty.

## 2b · What the common clock establishes

The two signs give the **same external orientation** $x$ on the
common clock. Only the return over the probe's own writing changes
orientation. As a control, prepare the imaginary launches
$(e_0\pm i e_3)/\sqrt2$ at 15 on the blank and rewritten forward
walks. Their contrasts are opposite. If the decoder silently
substitutes the conjugate input, it reverses both the inferred
writer angle and the clock angle. Using the actual launch
convention the extra tick gives −.163627 radians on both probes.
The real tables need neither imaginary launch. Pooling phase 0
and 3 erases the contrast and the sign test fails.

The [continuity argument](../../../../Lean/EventAlgebra/ObserverProtocol.lean#L181)
fixes changes in regional totals. [The neighbours know the charge](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L346)
requires the opening offset for an absolute total. The cancellation
and placed controls exhibit this ambiguity even after predicting work.
A directional memory of past transfers still accounts for the records.

**OW-01, OW-08 and OW-20.** This establishes a common work and
phase comparison on a specified preparation. A phase shared by both
members of the doublet measures their phase relative to another
block. The [one-charge proposition](../../../../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex#L1675)
requires a selected doublet and the surviving combination of two
generators. This experiment supplies neither that selection nor the
identification of an electron and its conjugate. Outgoing radiation,
physical distance, a Coulomb profile and its strength remain open.

From the repository root run
`python -B -m model.candidate_laws.duet.openwave.return_reference`.
