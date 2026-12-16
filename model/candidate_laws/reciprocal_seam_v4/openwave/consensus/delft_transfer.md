# What the wing records predict at Delft's analyzer settings

**2a · Observer measurements.** Delft recorded 196 wins in 245 event-ready trials.
With the stated analyzer mapping and symmetric local reporting errors the
coherent v4 preparation predicts 198.28 wins. Recording the middle alternative
after the first exchange lowers this to 166.39 even though all local rates and
the success fraction in the source experiment stay fixed. A comparison of
just two settings separates the latter transfer without using either quoted
fidelity.

## Two experiments and one supplied correspondence

* [Wing records](wing_records.json) are simulated follow-ups on Level 202,
  release `20261203-electric-seams-v1`, with the manifest SHA-256 in the
  [receipt](delft_transfer.json). The [three registrations](test_wing_records.py)
  use six holders each. After four local writes including waits on `004044`,
  the left half has 0, 1 or 2 marks with probabilities 1/4, 1/2, 1/4.
  The setting-independent flag for one mark is conserved during local analysis.
  Only this branch enters the detector calculation. The other attempts remain
  in the [source tables](wing_records.py). The complete-attempt CHSH scores
  37/16 and 27/16 assign both missed reports +1 and use different held
  exchange settings. There is no equation between the v4 flag rate and the
  probability of preparing an event-ready pair at Delft.
* [Hensen et al., Nature 526 (2015), 682–686](https://doi.org/10.1038/nature15759)
  give the combined initialization and single-shot readout fidelities,
  analyzer angles and Bell totals [on pp. 4–6, Figs. 2c and 4](https://arxiv.org/pdf/1508.05949#page=4).
  We use [Gill, AppliedMath 3 (2023), Table A1](https://doi.org/10.3390/appliedmath3020023)
  for the 16 observed counts in order \(++,+-,-+,--\), with the table's
  \(11,12,21,22\) assigned to \(00,01,10,11\) in the \(+++−\) game convention.
  The correspondence and the outcome labels are supplied. This is a
  retrospective count comparison.

| Alice, Bob | Observed counts | Expected counts, coherent, symmetric errors |
|---|---|---|
| 00 | 23, 3, 4, 23 | 22.06, 4.44, 4.44, 22.06 |
| 01 | 33, 11, 5, 30 | 32.89, 6.61, 6.61, 32.89 |
| 10 | 22, 10, 6, 24 | 24.25, 6.75, 6.75, 24.25 |
| 11 | 4, 20, 21, 6 | 5.55, 19.95, 19.95, 5.55 |

Apply \(u(\theta)=(\sin\theta,0,\cos\theta)\) at Alice's \(0,\pi/2\)
and Bob's \(-0.776\pi,+0.776\pi\). The product mean \(C=u_A^T T u_B\)
uses the spatial block of the reconstructed tensor and zero single means.
The right rail exchange is two local turns. Omitting them changes the
coherent prediction to 110.50 wins under symmetric errors with the same
analyzers. Realizing this exchange internally leaves the identification
of those axes with Delft's open.

## A test independent of the fidelity numbers

For the marked tensor \(T=\operatorname{diag}(0,0,-1)\), Alice's second
setting gives \(C_{10}=C_{11}=0\), so the entire ideal joint tables coincide.
Any fixed setting-independent reporting channel preserves this equality.
Condition on the row sizes and assume independent trials. Given 56 total
agreements in these two rows, the chance of at least 46 among the first 62 is

\[
 \sum_{i=46}^{56}\binom{62}{i}\binom{51}{56-i}/\binom{113}{56}
   =4.90142\,10^{-9}.
\]

The inequality direction follows the coherent prediction. Pairing any of the
first three rows with the fourth gives a tail below \(4.91\,10^{-9}\).
This diagnostic tests the marked alternative at those axes. Setting-dependent
reporting or changing the map can invalidate the equality.

## How much can readout asymmetry change the comparison?

Model independent local binary reports by conditional means \(a+s x\)
and \(b+t y\) given true signs \(x,y\). With equal weighting of the
two input signs, \(s=2F_A-1,\ |a|\le1-s\), and similarly for Bob. This
covers every classical channel at these positive gains. For reported
signs \(i,j\), each cell has probability

\[
  p_{ij}=[1+ia+jb+ij(ab+st C)]/4.
\]

Treating the measured combined fidelities \(0.971\pm0.002,0.963\pm0.003\)
as these channel averages is an assumption. We also vary each by twice
the quoted width, a sensitivity check without a simultaneous confidence claim.
Delft separately estimated source fidelity \(0.92\pm0.03\) and expected
\(S=2.30\pm0.07\) with its apparatus. Here the source tensor comes entirely
from the simulated wing counts. No independent model of those preparation
errors enters the transfer.

| Conditional model | Mean wins | CHSH | Full deviance | Win mass tail |
|---|---:|---:|---:|---:|
| Coherent, perfect readout | 209.38 | 2.819 | 11.391 | 0.01793 |
| Coherent, nominal symmetric | 198.28 | 2.459 | 5.996 | 0.68425 |
| Marked, nominal symmetric | 166.39 | 1.330 | 40.648 | 0.0000100 |

Observed \(S=2.42250\). Conditional on the setting totals, convolve the
four binomial win laws and sum masses no greater than the observed mass.
Given the eight agreement and disagreement totals, the two labels in
each pair split fairly for either symmetric model. Their exact conditional
deviance tail is 0.85693. The [code](delft_transfer.py) compares the integer
products \(\prod n_i^{n_i}\) at fixed pair totals, including ties. This
checks the individual labels without reusing the win statistic.

With arbitrary asymmetry the exact mean-win ranges are 197.9777–198.5915
and 166.0879–166.7017 at nominal fidelities. At twice the widths they widen
to 196.2614–200.1403 and 165.0522–167.5629 (rounded). Every joint table is
a convex combination of the 16 corner tables by separate affinity. Hence
linear extrema occur there. For full counts \(n_i\) and corresponding row
sizes \(N_i\), \(D(p)=2\sum_i n_i\log[n_i/(N_i p_i)]\) is convex.
The largest corner value bounds it above. The minimum corner value of its
tangent \(D(p_0)+2\sum_i n_i(1-p_i/p_{0i})\) at nominal symmetric \(p_0\)
bounds it below. Even at twice the widths \(D_{\rm coherent}<20.122\) and
\(D_{\rm marked}>34.970\), giving a full-count likelihood ratio over 1600
throughout both ranges. Maximizing each setting's win rate separately
also bounds the marked probability of at least 196 wins by \(1.26\,10^{-5}\).

These comparisons assume fixed responses and independent trials. They
do not reproduce the publication's arbitrary-memory Bell test, derive
spacelike separation, or identify a unique physical source. Any source
with the same relevant detector probabilities gives the same likelihood.
