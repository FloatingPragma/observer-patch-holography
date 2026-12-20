# Entropy, transfers and central readings at the same meeting

[Finite algebra](Native.lean) · [Settled reports](results.json)
· [Plan](PLAN.md) · [Effect of observing another sign](ENTROPY.md)

## 1 · Count the answers the load word leaves open

Let $f=P(a=b)$ on the [paired contact](README.md). Balance the input
polarities so the equal inputs have probabilities $f/2$ each and
unequal inputs $(1-f)/2$ each. The final offer is independently fair.
The two repeated words then have mass $f/2$ each and the other
four have mass $(1-f)/4$ each. Apply `prop:finite-record-bound` in
the [spacetime paper](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex)
to the eight possibilities for word and winner.

$$
 S=-f\ln(f/2)-(1-f)\ln((1-f)/4),\qquad K=f\ln2,
 \qquad S+K=\ln8-D_{\rm KL}(\mathrm{Ber}(f)\parallel\mathrm{Ber}(1/2)).
$$

Fair input pairs saturate the bound at $f=1/2$. At that point the
first changes of S and K cancel. [Lean](Native.lean) checks the word
table, bound and derivative. The eight matched histories are the
uniform reference when each mask receives equal weight. In the
192 fresh histories, conditional on the two feeder sums, eight of
17 were equal, with a 95% exact interval of 0.230 to 0.722.
Those counts alone are insufficient to establish saturation.

## 2a · The same source at three instruments

By the table, with J measured from the lower endpoint's word,

$$
 P(J=1)=P(J=-1)=(1-f)/4,\qquad
 K=\ln2\,(1-2E[J^2])=\ln2\,(1-4P(\text{mark at 242})).
$$

The last equality uses [the protected appointment](LOCAL.md).
Changing only current offers after the first write leaves the
pre-existing link in the [update](../../unison_shuttle/law.py)
unchanged. The loop gradient for that write uses this link. The
[central projection](../../unison_loom/connection.py) of the applied
generator is one. Thus the closing reading on 310 and the next
average opening there have form $m+J+\epsilon$, with the same
pre-gain centre m and separate errors. The opening average uses
the electric reading before another gradient update.

In the matched panels the ranges of C and the next average are
both 2. Subtract J and the ranges are below $4\times10^{-16}$.
For common noise and balanced gains, or independent fresh errors
of common mean and variance across arms,

$$
 \Delta E[C^2]=\Delta E[J^2],\qquad
 \Delta K=-2\ln2\,\Delta E[C^2].
$$

The same holds for the next opening average. With the convention
$C^2/12$ the coefficient becomes $-24\ln2$. No conversion to SI
energy is made. Retaining only the masks in which the lower home
wins leaves $E[J^2]$ unchanged and shifts the two mean squares by
+0.01309 and −0.31866. The offset times $2E[J]$ no longer cancels.

## 2b · Two sizes in the statistical survey

The [earlier geometry](../seat_rim/GEOMETRY.md) is now applied
to a **different four-way question** at 107. Read the winner at
106–107 and then whether 107 retained a single against 104.
The gate is a laboratory cut on the absolute standardized first
offer difference. It passes probability q, independent of the
first sign. Outside it count a single nonarrival symbol. Inside,
bias the second choice in a central interval of width parameter
k with $d=\mathrm{erf}(k/\sqrt2)$. Reversing the preference gives
profiles $(1\pm d)/4$, each value twice. Their square-root
separation is $\chi=\arcsin d$. Only this contrast was sampled.
Treating the full four-symbol simplex as an available round
survey and using the full separation as a radius are assumptions.

Within either arm choose sign h fairly. At 105 the signed mean
of the retained single is $hd$. At 107 it is $hd$ on the gated
test and $-hd$ on the gated reference, zero when the gate is
closed. The independent conditional choices therefore give
input products $+qd^2$ and $-qd^2$ respectively. **The two
preferences are set physically before the contact.** No final
answer is inverted in the reader. Mixing arms equally gives

$$
 f=\frac12+\frac{\Delta(qd^2)}4,\quad
 A=16\pi L^2q\sin^2\chi,\quad
 V=16\pi L^3 q^{3/2}(\chi-\sin\chi\cos\chi).
$$

At fixed V, $\Delta K=\eta\Delta A$ with
$\eta=\ln2/(64\pi L^2)$. This supplies the conditional
`thm:record-stationarity` implication on the six-word reader
by the [fixed-volume lemma](../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean).
The uniform reference uses identical sizes and opposite preferences.

| Reference width | $\Delta A/L^2$ | $\Delta K$ | $\Delta E[C^2]$ | Change in mark probability |
|---|---:|---:|---:|---:|
| 0.4 | 0.015666 | 0.00005401 | −0.00003896 | −0.00001948 |
| 0.6 | 0.074562 | 0.00025705 | −0.00018542 | −0.00009271 |

The final column is for 242. [Input intervals](run.py) enumerate
the gate and four binary results at each size, arm and polarity.
Within a cell these choices determine the word and J. The protected
ballot determines the mark up to a null tie. The common offsets
above determine the two central readings. We weight the 256
settled representatives by their input probabilities. The first
winner in place of 107's retained single gives zero contrast.
Giving cells equal weight instead of their calibrated probabilities
gives zero in each arm. These calculations check the conditional
law. The direct fresh sample does not resolve the small differences.
This integration cannot be used on later hand signs that vary
within an interval.

Both sizes give $\eta L^2=0.00344743$. This is an information
metric and a supplied preparation. Angular coverage, an observer's
physical ruler, and a physical energy response at fixed proper
volume are separate requirements.
