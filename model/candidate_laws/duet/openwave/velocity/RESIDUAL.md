# Could opposite clock shifts hide in the average?

**Observer 4 and the successive holders can rule this out for an extra
relative phase in the [six guided trips](AXIAL.md).** After correcting
the phase for each holder's ready count, the sharp clock reaches the
largest possible mean real response with the calibrated filters.
An extra shift of either sign lowers it, except for whole turns. A
different preparation with an upper reference gives a signed signal.

[Reader](residual.py) · [Finite algebra](Comparison.lean) ·
[Conditional detector tests](test_axial.py) · [Recorded replies](axial.json)

## 2a · What to record

Prepare the two signs separately as in [the protocol](AXIAL.md). For
each arm use equal numbers of copies with settings $j=0,1$ at the final
0–4 cancellation, or draw the setting independently and fairly. Use all
copies, including arbitrarily long waits. The setting first acts on the
hands at joint approval. The following inputs suffice.

* After the common generating hold, collect all paired answers on
  requests involving the sign through the final joint approval. Include
  the last ready reply. The holder changes at a transfer. Keep the
  counts by request and count each holder ready even if its peer waits.
* For the sharp input, score the tag at 4 by
  $Y=1_{\mathrm{tag}=0}+1_{\mathrm{tag}=3}$. For the upper reference
  omit the generating hold and use the difference instead.

The holder prices are $(4,4,3.5,3.5)$ six times, then 4. The peers have
the same prices except for 3 at the stop. These are supplied by the
preparation and checked from the transactions. No address outside the
carrier list enters the statistic.

## 1 · Calibration on each paired history

Let $a_0,a_1$ be the two unnormalized score components just after the
generating hold. The initial sharp ground stays sharp during all its
retries. The hold supplies the port 0 turn through $s\pi/6$ for sign
$s=\pm1$. For the reference take the two components of the prepared
$(e_0+e_3)/\sqrt 2$ and absorb the known final strict minus on $e_3$
into $a_1$. Put $w_i=\|a_i\|^2$. The corresponding scores are $0,\Delta$,
where $\Delta=1$ for the sharp input and $\Delta=(3+\sqrt5)/2$ for the
reference. All intermediate axial turns commute with the filters and
cancel over the six blocks up to the link phase.

For paired history $h$, let $K$ count holder approvals and $g_i$ be
the product over holder replies of $p_i(Q)=\exp((i\Delta-Q)/16)$ for
ready and $1-p_i(Q)$ for wait. The peer factors are common to both
scores. Define

$$
 Z=w_0g_0+w_1g_1,\qquad L=\sqrt{g_0g_1}/Z,\qquad A=K\Delta/16 .
$$

Every finite supported history has $0<L\le 1/(2\sqrt{w_0w_1})$.
An individual $L$ can exceed one. The two components immediately before
the final turn are proportional to $\sqrt{g_0}a_0$ and
$\sqrt{g_1}e^{-iA}a_1$, allowing a further relative phase $e^{-i\delta}$
on the latter. Write $z=e^{i\delta}$ in the positive-angle convention.
We also allow loss of coherence by a complex factor of modulus at most
one, with the same conjugation convention.

Let $U_j$ be the port 5 turn through $(2j-1)\pi/6$ and $O$ the score
operator in the basis at 4, including the effect of unread work answers.
The sum of the two tag projectors is unchanged by the work filter.
Their difference is multiplied by $(2\sqrt{22}+2)/15$, since it only
connects different scores. Set

$$
 B_j=\frac{\sum_i g_i\langle U_j a_i,O U_j a_i\rangle}{Z},
 \quad c_j=2\langle U_j a_0,O U_j a_1\rangle,\quad
 M_{j,:}=(\Re c_j,\Im c_j).
$$

Expansion gives the conditional mean

$$
 E[Y\mid j,h,z]=B_j+L M_{j,:}
 \begin{pmatrix}\Re(e^{iA}z)\\ \Im(e^{iA}z)\end{pmatrix}.
$$

The determinants of $M$ are about $-.00092559037$ and $-.51989027$
respectively for either sign. These precede averaging over replies.
The reader checks the sharp determinants with 192-bit interval arithmetic.
For the reference, the two entries $c_j$ are conjugates. With
$t=1-\sqrt3/2$ and $q$ the upper port projector expectation on $e_3$,
one is proportional by a nonzero real factor to
$(1-.4t+.2i)(1-qt+.5qi)$. For $0\le q\le1$ its real part before
scaling exceeds $.71$ and its imaginary part is at least $.2$.

## 2a · One comparison across all the words

Compute one complex score for each copy,

$$
 T=2 e^{-iA}\big((M^{-1})_{0j}+i(M^{-1})_{1j}\big)(Y-B_j).
$$

The distribution of $(h,z)$ must be the same at both settings. A shift
may depend on every prior answer and may itself be random. Averaging
over tags and settings gives $E[T\mid h,z]=Lz$ by
[two_settings](Comparison.lean). No repeat of the same history is
needed. This assumes unchanged populations, reply filters, analyzer,
timing convention and turns. It tests the net relative phase at the
stop. Several changes that undo one another before the stop are invisible.

The mean weight $V=E[L]$ follows from summing every retry sequence.
Multiplying by the history probability cancels $Z$. For each request
write $r$ for peer readiness and $p_0,p_1$ for the two holder
probabilities. The three unsuccessful joint replies give a geometric
ratio $\sqrt{(1-p_0)(1-p_1)}+(1-r)\sqrt{p_0p_1}<1$. Thus

$$
 V=\prod_{\ell=1}^{25}
 \frac{r\sqrt{p_0p_1}}
 {1-\sqrt{(1-p_0)(1-p_1)}-(1-r)\sqrt{p_0p_1}} .
$$

| Preparation | Stationary $E[T]$ | Six trips $E[T]$ |
|---|---:|---:|
| Sharp, either sign | .93089557 | .93089557 |
| Upper reference, double | .50442343 | −.04828520 + .50210710i |
| Upper reference, vacancy | .50442343 | −.04828520 − .50210710i |

For $|z|\le1$ the [pointwise inequality](Comparison.lean) implies

$$
 E[L|1-z|^2]\le 2(V-\Re E[T]).
$$

Every request finishes almost surely and $L>0$. Equality of the real
mean with $V$ therefore forces $z=1$ almost surely. For pure shifts
and a deficit at most $\epsilon$, the fraction of weight with principal
angle of magnitude at least $a\in(0,\pi]$ is at most
$\epsilon/(V(1-\cos a))$. A $1/16$ radian shift on every sharp copy
would lose about .00182 in the real mean even with random sign.

These are predictions at probability resolution. The [16 runs](axial.json)
exercise the reader. Some single-copy scores exceed 160 in magnitude.
Their average cannot resolve that deficit. The [tests](test_axial.py)
replay each prefix and sum the complete successful detector branches at
both settings. They check the recovered angle with no change and with
two extra calibration rotations. The latter are sensitivity tests.

## 2b · What this leaves open

The [rest-energy argument](../../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1395)
and [internal clock hypotheses](../../../../../Lean/Geometry/InternalClockRestFrequency.lean#L427)
require independent mass and frame information. A portable oscillator
counting holder approvals fits the sharp result. The upper shift is the
signed link phase. Neither supplies physical speed or the
[mass shell](../../../../../Lean/Geometry/MassShellKinematics.lean#L52).
A common phase, the [individual energy split](../radar/PARTITION.md),
other paths and [free stops](../free_age/FREE_STOP.md) need separate
comparisons. OW-02, OW-03, OW-21 and OW-30 keep their grades.

~~~sh
python -m model.candidate_laws.duet.openwave.velocity.axial
python -m model.candidate_laws.duet.openwave.velocity.residual
python -m pytest -q model/candidate_laws/duet/openwave/velocity
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/velocity/Comparison.lean
~~~
