# Can the electric meters time a carried hand?

**2a · Yes in the calibrated transport law.** Homes 0 and
319 compare 5,272 signs on the four 320-home Unison Loom
settlements. Leave the true electric history unknown.
The meters and signs require a positive turn. With both
types of meter the electric coefficient per write lies in
**0.268–0.519**, with the hand's own rate free over one turn.
The two settings in Loom are \(1/3\) and \(\pi/6\).
The comparison permits both.

**2b · The time unit is open.** A write groups three local
appointments. The comparison fixes neither the elapsed
proper time of a write nor a rest frequency of the carrier.
The [delay survey](DELAYS.md) measures when a group can
decide a question. Identifying either reading with the flight
time of a particle requires a separate comparison. Loom is a
candidate. Arc is the reference. The final law is open.

[Reader](meter_hand.py) · [Independent normal equations](test_meter_hand.py)
· [Two local forecasts and a return current](RING_MEMORY.md)
· [Charge selection](CHARGE_CLOCK.md) · [Energy comparison](HAND_SOURCE.md)

## Which part of the prediction comes from a field calculation?

Use the [eight existing deliveries](manifest.json), LF SHA-256
`e3258697510fb6aa50601e39b25d72e198b694b72623e49ffa0cb7fb54b80902`.
The L1 receivers are 0 and 79. Freeze their
[reference turn](clock_fit.json) at 0.525344 radians per write
for choosing the comparison. The L2 recipients match both
ends of each contact and use the [checked prefix](READER.md)
through local write 24. A sign enters once, including a
failure, a path through several contacts or a hand that
stayed put. The shorter panel omits L2-6093 by length.

Condition on the load preparation, appointments, opening
differences, gains and trigger masks. Keep the port turns,
initial link, analyser and reset in the [law](law.py).
A calibrated [replay](reader.py) supplies the two block
rotations. Divide out the central angle accumulated after
initialization. The other rotations depend on the full
calculated link history. This is a calibration of the
apparatus. The test allows the central electric signal
entering the hand to differ from the calculated one.

For sign i write \(t_i\) for the number of completed writes
before its firing write, \(r_i\) for hand age and \(u_i\)
for its signed path across seams in that write. Every
crossing triggers a reset at the end of the write. Follow
the swaps even when a pair disappears. With \(a_i\) and
\(Z_i\) the offset and complex coefficient after removing
the central angle, test

\[
 X_i=\frac5{18}\sum_{j=1}^{t_i}u_i^T e_j,\qquad
 p_i=a_i+\Re[Z_i e^{-i(r_i\theta+kX_i)}].
\]

Here \(e_j\) is the true closing signal, \(5/6\) the difference
of the block weights, and \(d=k/3\) the trial electric turn.
The launch term vanishes for \(t_i=0\). The [sign
formula](CLOCK_FIT.md) includes the pulses in this firing
write. Summing the electric signal starts at preparation
even for a recently reset hand, since the link retains
its turn. The age starts at reset. Sign draws are independent
conditional on these signals and settings.

## Two measurements of the electric history

Use the [balance conventions](BALANCE.md). Let \(D\) take
outward sums, \(C\) contain ring boundaries, \(M\) contain
ring lengths divided by six on its diagonal, \(B=CM^{-1}\),
\(h=1/3\) and \(f_j\) be the lower-home gains. Let P project
onto gradients and \(Q=I-P\) onto circulations. Write
\(F_j=\sum_{\ell\le j}f_\ell\). In both comparisons
\(De_j=DF_j\). Hence \(Pe_j=PF_j\).

* **Electric.** Average closing and next opening mean to get
  \(y_j\). The variance per seam is \(3/2\). Use
  \(PF_j+Qy_j\). This allows every circulation history.
* **Joint.** Also use the reported loop combination \(z_j\)
  with mean \(g_j\) and variance \(39/25\). Assume
  \(e_j-e_{j-1}=f_j-hBg_j\), starting from zero. Allow every
  sequence of loop means. The reader fits the prefix as a
  whole after delivery. This is a comparison of records.

For the joint fit write \(B=U S V^T\) on the nonzero
modes. On mode m the unknown vector over time is
\(x=U_m^T(e-F)\). There are two independent readings,
\(U_m^T(y-F)\) of x with variance \(3/2\), and
\(-h S_m V_m^T z\) of its first difference with variance
\(b_m=(39/25)h^2 S_m^2\). With the first difference matrix
\(\Delta\) using a fixed zero opening, weighted least squares
has covariance
\[
 K_m=(2I/3+\Delta^T\Delta/b_m)^{-1}.
\]
It is unbiased for arbitrary x. Modes have independent
errors. Sum the fitted histories with the same paths and
prefixes as in \(X_i\) to obtain \(\widehat X_i\). For the
first \(t_i\) entries selected by \(l_i\), the variance is
\[
 v_i=(5/18)^2\sum_m(u_i^T U_m)^2 l_i^T K_m l_i .
\]
Use \(K_m=3I/2\) for the electric fit. The tests solve
directly for every loop mean on a short record.

## What the recipients can distinguish

| Comparison | Signs | Hand rate in radians | Electric turn d |
|---|---:|---:|---:|
| Electric | 5,272 | 0.454–0.626 | 0.266–0.555 |
| Joint | 5,272 | 0.454–0.626 | 0.268–0.519 |
| Joint without 6093 | 3,919 | 0.447–0.639 | 0.257–0.543 |
| Joint on surviving charges | 1,908 | 0.276–0.860 | 0.253–1 |
| Charge alone | 5,272 | excluded | excluded |
| Charge alone without 6093 | 3,919 | excluded | excluded |
| Circulation alone | 5,272 | excluded | excluded |
| Circulation alone without 6093 | 3,919 | 0.411–0.633 | 0.766–1 |

These are outer ranges on \(0\le\theta\le2\pi,\ -1\le d\le1\).
In the charge control use only \(PF\) in the hand phase.
In the circulation control use only \(Qe\) in that phase,
retaining the joint instruments. Both leave the other
rotations fixed. The shorter history permits a large
circulation response. The upper endpoint 1 is the search
boundary. No separate limiting precision is inferred there.

## A test allowing every unknown signal in the stated class

Reuse of an electric reading across signs matters. Put
\(c=(5/18)^2(3/2)\) and
\[
 A_{ij}=c\min(t_i,t_j)\sum_e |u_{ie}u_{je}|,\qquad
 R_i=\sum_j A_{ij}w_j/w_i,\qquad w_i=1/(1+t_i).
\]
Use zero across distinct settlements. The phase error
covariance is bounded above as a quadratic form by
\(\mathrm{diag}(R_i)\). Indeed \(K_m\le3I/2\) and projection
is a contraction. Replacing the input covariance by white
noise of variance \(3/2\) leaves absolute entries bounded
by A. Apply \(2|x_i x_j|\le x_i^2w_j/w_i+x_j^2w_i/w_j\).

For proposed parameters form
\[
 L_i=Z_i\exp[k^2v_i/2-i(r_i\theta+k\widehat X_i)],\quad
 V_i=1/4+k^2R_i|Z_i|^2\exp(k^2v_i).
\]
The Gaussian characteristic function gives
\(\mathbb E\Re L_i=p_i-a_i\). For any fixed weights b and
plus indicators Y the following score has exponential
moment at most one under the proposal,
\[
 S=\sum_i b_i(Y_i-a_i-\Re L_i)-\tfrac12\sum_i b_i^2 V_i.
\]

For the signs this follows from Hoeffding's bound. For the
independent normal errors the squared gradient of
\(-\sum b_i\Re L_i\) in standard normal coordinates is at
most the remaining variance term by the covariance bound.
For completeness, for a smooth bounded F of a standard
normal G with gradient norm at most H, use an independent
copy J and \(G_t=tG+\sqrt{1-t^2}J\). Differentiate
\(\mathbb E[e^{sF(G)}F(G_t)]\) in t. Normal integration by
parts in G and J cancels the second derivatives and leaves
\(s\mathbb E[e^{sF(G)}\nabla F(G)\cdot\nabla F(G_t)]\).
For \(s\ge0\), integrating from zero to one and dividing by
\(\mathbb E e^{sF(G)}\) bounds the derivative of the centred
log moment by \(sH^2\). Integration to one gives \(H^2/2\).

**Continuous search.** Use 16 by 24 initial boxes and six
bisections of both axes. At each box centre choose b as
the difference of the reference and trial sign probabilities
using the calculated drive in each, divided by the centre
\(V_i\). The reference uses the L1 hand rate and the full
native phase even for a restricted trial. These weights
use no L2 outcomes or meter errors. They can lose power if
the guide is poor. The test uses the measured phase.

Hold those weights fixed. For half-widths u and w in
\(\theta,k\), let \(m=|k|+w\) at the centre. Bound the
linear part of the summed score by the absolute slopes
times the widths. The remainder for each L has magnitude at most
\[
 \tfrac12|Z_i|e^{m^2v_i/2}
 [(u r_i+w(|\widehat X_i|+m v_i))^2+w^2v_i].
\]
This follows by two differentiations along a box radius.
Use \(V_i(m)\) for the penalty. Exclude only boxes whose
lower bound exceeds \(\log 2000\) with \(10^{-7}\) numerical
allowance. Skipping boxes inside reported coordinate extrema
can only enlarge the enclosure.

For any true parameter follow one fixed sequence of covering
boxes. At most seven fixed tests on that sequence can drop
it. A union bound over eight fits, eight [local comparisons
and ten impulse tests](RING_MEMORY.md) gives nominal error
at most \(74/2000\) for these comparisons under their
respective assumptions. This is an exploratory archive
analysis. It gives no such guarantee across the selection
of questions, changes of instrument or calibration errors.

~~~sh
python -B -m model.candidate_laws.unison_loom.meter_hand
python -B -m pytest -q model/candidate_laws/unison_loom/test_meter_hand.py
~~~
