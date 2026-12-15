# Can an electric survey distinguish the two entropy changes?

**A survey confined to the field and continuing write counts gives
identical histories. An extra charged probe reads either change through
one electric bit.** Its fourth contact after starting the probe sequence
is the first that distinguishes the preparations. This is a measurement
of the material correlations on separate trials.

[Checks on both groups](test_field_survey.py) ·
[Source settings](matched_sources.md) · [Tagged alternative](source_variation.md)

## 2a · Which records stay identical?

Use the [nine-holder registration](nested_screen.md), Level 202 radius
3000, release `20261203-electric-seams-v1`, seed 2026120202, manifest
SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`.
The simulated follow-ups vary \(Y_1,Y_3\) at fixed exterior. The
observers start just before DG and count continuing records including
waits. Both G's and B's switch rates w can change independently while
every unprobed pair distribution stays fixed.

Restrict the survey to the same initial field and apparatus marginal,
the same rule for issuing writes, and the same available horizons.
Observers may choose field pulses, mirrors, stopping rules or delays
using earlier field and timing replies. No colour reading or preparation
label controls that choice. During the material release keep all
participants in the three colour levels.

**1 · The [exchange rule](../../SPEC.md#the-local-comparison) gives
zero electric kick on every such basis word.** All charges equal +1
in thirds. Thus the swap is a colour swap times field identity. On
each matching the exchange unitary factors from the common electric
evolution. This holds on coherences too, for arbitrary allowed initial
flux. On a [stopped handoff](../row_27/aperture_delay.md) the terminal
charges and seam shifts supply no colour information. The inherited
[free face step](../../../reciprocal_seam/SPEC.md#electric-seams) can
be used before or after the release with its own supplied timing.
No simultaneous transverse radiation and release is assumed.

For each past transcript h retain the unnormalized field and apparatus
marginal \(\sigma_h\), including any detector memory. A field outcome x
updates it to \(\mathcal D_{h,x}(\sigma_h)\), with the same map on both
arms. Tracing out the colours removes any separate trace-preserving
colour evolution, even on initially correlated inputs. A classical
wait or dispatch chosen from h also has the same rule. By induction
the marginals and their traces, the probabilities of **all** finite
transcripts, agree at every available delay. Pair blindness was not
needed. A colour-dependent clock, a controller preserving interference
between different contact histories or a measurement of the exchange
term would need a new check. This argument extends the
[quiet field comparison](../rest_reference/field_blind.md) to these
drives without requiring vanishing face incidence.

## 2a · A charged check on the same triple marginal

On fresh copies take the GHI or BFA marginal of the prepared source at
release. Reprepare the fourth site with a lower, label 5 of charge −3.
Use a separate four-holder tree with zero exterior flux. Orient the
probe link towards the middle holder and the two other links away
from it. Their initial readings are \((-3,-1,-1)\), giving the
required divergence at all four sites. Supply the new inventory,
exterior and enrollment. There is no change to the exchange rule.

| Triple | Probe | Contacts in priority order | Probe's terminal local count |
|---|---|---|---:|
| GHI | D | GI 9, DG 10, GH 11, GI 9, DG 10 | 5 |
| BFA | C | CB 4, BF 15, BA 26, CB 4 | 4 |

The G trial includes an initial wait by D. GI preserves the input
because it is scalar in each permutation sector. In both trials start
the following four visits at first probe contact. Record whether the
probe link reads −3 at the last visit. The other answer is +1. Do not
record the route in between. All earlier sharp terminal electric layouts considered
on separate copies have unchanged probabilities. Up to the second
probe contact, each possible final lower location has a unique route
and all accompanying colour turns preserve norm.

**Return calculation.** Denote the first and second internal swaps
by X and Y and put \(T_X=(I+iX)/(1+i)\), likewise for Y. On the
matched family both swap means are \(1/3\) and the cycle is real.
The [two successive odd answers](price_noise.md) give
\(w=(1-\langle YX\rangle)/2\), hence
\(\langle T_Y T_X\rangle=1/3-iw\).

The electric squared sums are 11 for the lower on any leaf and 3
for the lower at the middle. Set \(g=\pi/4\), \(x=4/108\),
\(\nu=\sqrt{g^2+x^2}\). Removing the common phase
\(e^{-i(g+7/108)}\) per visit, a leaf stay, middle stay and transfer
on the lower's active edge have amplitudes
\[
 a=\cos\nu-ix\sin\nu/\nu,\qquad \bar a,\qquad b=ig\sin\nu/\nu.
\]
Only two routes return. Staying at the probe leaves two colour turns
with relative phase \(e^{i(g-x)}\) each. Leaving it requires two
middle stays before coming back. The return operator and probability are
\[
 A T_Y T_X+B I,\qquad A=a^2 e^{2i(g-x)},\quad B=b^2\bar a^2,
\]
\[
 p=|A|^2+|B|^2+2\Re[A\bar B(1/3-iw)]
   =.183738143950+J(w-4/9),\qquad
 J=2\Im(A\bar B)=-.241539387377
\]
with decimals rounded. Thus the mean electric reading is \(1-4p\).
The [opposite settings](matched_sources.json) predict high minus low
**−.0002235998425 at D and +.0002235998425 at C** in p.
Errors below .00011 per probability preserve both signs. Keeping an
unread sharp record of the probe link immediately after first contact
kills the cross term. Then p is .312738597456 on every arm. The
checks use interval arithmetic on the amplitudes and independent
exponentiation in all ten colour inventories. No sampling precision is
claimed.

[Splitting the reference trials](blank_capacity.md) by earlier parity answers gives a larger contrast on this apparatus. The two conditional return frequencies are .1703193 and .2105759. They agree when the charged route is recorded.

## 2b · Which inference is still missing?

For the [class register](class_screen.md) at the reference,
\(dZ=(3\ln3/10)\,dp/J\). This predicts an independently testable
material reading. The extra charged trial changes the release and
supplies no physical area, lapse or light trajectory. Conversely,
if both proper area and volume were read solely from the unchanged
field and write histories, both would be constant on the two drives.
That would contradict \(\eta\,dA=dZ\) at fixed volume if those
variations are admitted. A [boundary survey](rim_balance.md) needs
an additional channel independently calibrated to the same regions.
