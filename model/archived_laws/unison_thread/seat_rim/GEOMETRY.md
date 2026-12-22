# Which area does a comparison measure?

**Conditional result.** A particular finite question on the common
journal obeys entropy stationarity at fixed **statistical** volume,
at both tested sizes with one gain. Changing which information the
question retains changes the gain, even to zero. A physical
interpretation would have to select that question and calibrate
its geometry independently.

[Preparation and measurements](README.md) · [Comparison proof](CompareRim.lean)
· [Scale proof](RadiusGain.lean) · [Numerical checks](scale.json)
· [Two-home control](PAIR.md)

## From separate answers to a score

Each four-way choice has a first binary contact followed by a
binary contact on the selected side. The three questions have
sign vectors $(-,+,-,+)$, $(-,-,+,+)$ and $(-,+,+,-)$.
Each question is balanced and different questions are orthogonal.
The [slot checks](test_trials.py) establish disjoint contacts
on write 5 with no subsequent contact leading back into another
tested input. The fresh errors supply independent decisions.

A standardized offer difference is a unit normal. Forcing the
order on the central interval of half-width k favours one side
with probability $(1+d)/2$, $d=\operatorname{erf}(k/\sqrt2)$.
At 0 and on arrival at 294, for sign h and chosen question σ,
the four probabilities are

$$
 w_i=(1+h d\sigma_i)/4 .
$$

For the low bit bias just the first contact. For the high bit or
parity bias the two possible children instead. The gate at 294
uses the normal quantile of q and is independent of both choices.
The original three-home reader uses a fair fallback on nonarrival.
Thus for agreement scored +1 and disagreement −1 the conditional
mean on arrival is $(hd)^2$ and the overall mean is $b=q d^2$.
Crossing questions gives zero. This uses a supplied preparation
and the same orientation at both sites. The readers receive the
question and the words. They need no knowledge of d, q or area.

## A radius in a family of probability distributions

Take the report recording nonarrival or one of four seats. At fixed
q its Fisher metric on the conditional weights is

$$
 ds^2=L^2q\sum_i dw_i^2/w_i=4L^2q\sum_i dx_i^2,
 \qquad x_i=\sqrt{w_i},\quad \sum_i x_i^2=1 .
$$

Here L fixes units. The three sign vectors divided by two form
an orthonormal tangent basis at equal weights. The full simplex
is a family of possible preparations as in the [previous
derivation](../seat_stock/GEOMETRY.md). These measurements sample
three axes. The affinity of opposite settings is $\sqrt{1-d^2}$.
Their angular separation is $\chi=\arcsin d$. Each endpoint is
only $\chi/2$ from the centre. Use the **full separation as the
length of a radius** about equal weights. This is a stated
convention. With half this length the area ratios at the two
reference sizes would be 0.25635 and 0.26423.

The radius fits the positive chart because the nearest face is
at angle $\pi/6$. On the round sphere of radius $2L\sqrt q$, integrate
the shell with area proportional to $\sin^2\chi$ to obtain

$$
 A=16\pi L^2q\sin^2\chi=16\pi L^2 b,\qquad
 V=16\pi L^3q^{3/2}(\chi-\sin\chi\cos\chi).
$$

We supply this survey. V fixes the second width without using
the measured correlation. Neither a change of q nor a change
of width measures elapsed time.

## Finite ceiling and its derivative

Take equal weights of a test arm and a reference arm. Set a flag
on positive scores for test and negative for reference. Then
$f=P(\text{flag})=1/2+(b-b_0)/4$. Home 258 has an independent
uniform four-way answer from two unmodified choices. The selected
inside question returns only the flag when set and otherwise
returns that answer. All three reports remain in the delivered
record. Eight possible joint symbols compress to five with
multiplicities $(4,1,1,1,1)$. The mean log multiplicity K and
entropy S satisfy

$$
 K=f\ln4,\quad S=-f\ln f-(1-f)\ln((1-f)/4),\quad
 S+K=\ln8-D_{\rm KL}(\mathrm{Ber}(f)\parallel\mathrm{Ber}(1/2)).
$$

At matching preparations the bound saturates. With L fixed,

$$
 K-K_0=\eta(A-A_0),\qquad \eta=\ln4/(64\pi L^2).
$$

Apply `prop:finite-record-bound` in the [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex).
This instrument changes both the flag probability and radius
normalization in `prop:full-surface`. The gain here follows from
the count above. The [Lean calculation](CompareRim.lean) takes
the calibration as a hypothesis. On a smooth fixed-V path varying
q on both sides of the reference, the width exists locally since
$\partial_\chi(\chi-\sin\chi\cos\chi)=2\sin^2\chi>0$.
The saturated bound implies $\dot S+\eta\dot A=0$ by
`thm:record-stationarity` and [`saturated_ceiling_on_fixed_volume_path`](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean).
This derivative is a theorem for the stated family. The measured
finite differences have the resolution given in the [report](README.md).

## When does one coefficient work at two sizes?

Allow another positive round scale m(q) in place of q in the
metric and use its own fixed volume. Keep the same two-home score.
Write $s=\sin^2\chi$, $B=\chi-\sin\chi\cos\chi$ and
$\Phi=s-\tfrac32\cot\chi\,B$. Differentiating with respect to q
at fixed $m^{3/2}B$ gives

$$
 A'/(16\pi L^2)=m'\Phi,\qquad
 K'/(\ln4/4)=s-(q m'/m)(s-\Phi).
$$

For distinct radii $\Phi/s$ differs. Its derivative has the sign
of $(1+2\cos^2\chi)\chi-3\sin\chi\cos\chi$, zero at 0 with
derivative $4\sin\chi(\sin\chi-\chi\cos\chi)>0$ in the chart.
Eliminating a common coefficient at two sizes forces $qm'=m$
[by finite algebra](RadiusGain.lean). If this holds throughout
an interval then m is proportional to q there. At one q it
constrains only the local slope.

| Conditional report | m | First gain times $L^2$ | Second |
|---|---:|---:|---:|
| 294 including gate | q | 0.006895 | 0.006895 |
| 0 | 1 | zero area slope with changing K | same failure |
| Independent seats together, given the sign | 1+q | 0.195469 | 0.088092 |

These [controls](scale.py) restrict a class of statistical rulers.
The result cannot select a physical scale, a physical inside,
a stress source, or the independent frame comparisons needed for
gravity. Even the [same measurements](PAIR.md) permit a different
coefficient. The older [unchanged inside question](../seat_stock/GEOMETRY.md)
still fails across radii.
