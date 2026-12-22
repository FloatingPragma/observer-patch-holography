# A repeatable phase reading on a freely recurring pair

**Observers 1 and 4 predict the result at 6.** A sign leaving 0
spends one work unit. Retracing its step refunds the payment.
The single going the other way reads a relative phase. Only 7% of
first questions give a return. The contrast survives counting all misses.

[Calculation](return_link.py) · [Receipt](return_link.json) ·
[Blank comparison](RETURN_CALIBRATION.md) · [Archived runs](FREE_PHASE.md).
Run `python -m model.candidate_laws.duet.openwave.return_link` from the
repository root. These are calculated probabilities and a proof
of recurrence. The finite sample size below is a forecast.

## 1 · Why the measurement repeats

Use the [recurring pair](row_04/CONFINED.md) on L0. Start with sign
$s=\pm1$ at 0 and $-s$ at 13, all other loads single. Begin with
blank edges and reserve 3, adding one half each at 0 and 1.
Prepare the upper doublet $e_3$ at 0 and $e_0$ at 1, 4, 6, 13.
Use the usual opening hand elsewhere. Leave the lottery free.

Whenever the sign leaves 0 for $j=1,4,6$, read the phase on the
new single at 0. Mark tag 0 with $\sigma=+1$ and tag 3 with
$\sigma=-1$. These prepare $(e_0+\sigma e_3)/\sqrt2$ up to overall
phase. The other tags have only one block and give no phase reference.
Use **all marked departures** on that arm. This selection precedes
the return question.

Every arm supplies infinitely many marks almost surely. The
[216-record argument](row_04/confined.py) reaches a funded edge
$(0,j)$ in boundedly many changes, each with uniformly positive
chance. Reversing both loads negates the signed edges and interchanges
the odd choices, preserving affordability. Either launch immediately
or first let $j$ have a ready quiet load contact with either other
neighbour in either orientation. Both neighbours are single.

Write $M$ for the ready filter at $j$ at price 3.5, $U$ for the
turn of the single on departure. Stack rows 0 and 3 of

$$U M V,\qquad V=I\quad\text{or}\quad V=U_{q,\pm}M$$

over these five disjoint prefixes. The other participants have
uniformly positive readiness. Summing the work replies for the two
tags gives precisely the squared norm on those rows since their
projector commutes with every work filter. Using the [interval
turns](current.py), elimination on the real and imaginary parts
certifies full column rank in all six cases. The smallest numerical
singular value across them is about .031. Compactness gives a
strictly positive minimum on the unit sphere. Thus after every past
there is a uniform positive chance of a mark in a bounded number
of proposals. Iteration gives recurrence without a practical deadline.

## 2a · The question at 0

Take **0's first question after the mark**, including a wait.
If the sign returns then, read the phase on the new single at $j$.
Score $X=+1$ for the same tag, $-1$ for the other of 0 and 3.
Score zero for every other answer and every failure to return.
Sum all work answers. The code checks all 180 settings while away,
of which 27 touch 0. Only the reversing setting can move either sign
or change payments. Questions away from 0 preserve the visitor's
doublet and readiness. No shared time is inferred.

Write $p=e^{-3\beta}$ and $d=e^{(\gamma-3)\beta}$. A proposal
touches 0 with probability $11/80$. The return setting has weight
$w=(13/1200)/(11/80)=13/165$ on its next question. The
return chance per mark is $wd(p+d)/2=.06944554$.

On this return let $U$ denote the single's turn of angle $s\pi/6$.
The incoming edge is $-s$. Write $\phi_j=1$ at even homes and $i$
at odd homes for the analyser phase. Work filters $K_l$ reduce
coherence by $v=\sum_l (K_l)_{00}(K_l)_{33}$. Then

$$
 B_j=\overline{U_{00}}U_{33}\overline{\phi_j}e^{-i\beta\gamma},
 \qquad \mu=E[X]=wd\sqrt{pd}\,v\Re(B_j e^{is\theta}).
$$

The [work comparison](WORK_PHASE.md) predicts $\theta=5/18$.
The pure doublet's common phase is invisible. Deleting or reversing
the link phase changes the contrast while preserving payments,
return rates and the probability of tags 0 and 3 combined.

| Sign | Receiver | Mean | Link deleted | Link reversed |
|---|---:|---:|---:|---:|
| + | 1 | −.007462 | −.020935 | −.032802 |
| + | 4 | .042095 | .032918 | .021218 |
| + | 6 | .048400 | .043633 | .035521 |
| − | 1 | −.009062 | .004972 | .018624 |
| − | 4 | .048726 | .043407 | .034760 |
| − | 6 | .049244 | .048866 | .044741 |

The calculation sums the [pair operators](../quantum/instrument.py)
and checks the executable detector probabilities separately. For each
sign use the means at 1 and 4 to solve for $\cos\theta,\sin\theta$.
The response matrix has condition number 1.56. Both fits recover
.277778 radians and predict the held mean at 6 within $10^{-12}$.

## 2b · Which angle do the records determine?

With calibrated turn phase $\eta=\arg(\overline{U_{00}}U_{33})$
for the positive sign, allow an unknown fixed phase $\chi$ per arm.
Divide each mean by its positive calibrated amplitude. The two
values are $x_\pm=\cos(\chi\pm(\eta+\theta))$. Thus $\theta$ belongs
to $(\pm\arccos x_+\pm\arccos x_-)/2-\eta$ modulo $\pi$. At 1 and
4 the only common value is .277778. It also occurs at 6. A hypothetical
absolute error of .0001 on each normalized mean keeps the alternative
intervals separated. The receipt bounds the inverse-cosine error.
The [blank comparison](RETURN_CALIBRATION.md) also removes the need
to know the turn phase.

### A finite decision against two fixed alternatives

For one sign and arm the entire law of the corrected score is fixed
given any past at the mark. Its nonzero probability is
$V=wd(p|U_{00}|^2+d|U_{33}|^2)/2$ and the two signed probabilities
are $(V\pm\mu)/2$. Marks recur and the preceding score is settled
before the next mark. Induction gives independent identically
distributed scores on that arm. Launch spacings need no such property.

Compare each fixed control with Duet using only receiver 1.
For score laws $P,Q$ the expected square root of the likelihood ratio
under $P$ is $(\sum_x\sqrt{P_x Q_x})^N$. This bounds the chance that
$Q$ equals or beats $P$. A union bound over two controls and two
signs gives an error probability below .001 at **23,289 marks per
sign** under Duet. This applies to simple tests with known response.
At that sample size the normalized mean at 1 still has standard error
about .033, far larger than the hypothetical .0001 above.

The sign convention is relative to the chosen quadrature. Identifying
an electric unit, a physical force at calibrated distance or the
phase of a free massive wave requires further readings.
