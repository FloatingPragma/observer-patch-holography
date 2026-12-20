# A circle coordinate and an integer record of the route

**Receiver 14 can rewrite the central electric readings as differences
of one scalar, plus the recorded integer transfers.** The scalar has a
circle-valued part that the receiver can reconstruct from just eleven
edge contrasts. In a pair of controls even the entire circle map and
the endpoint charges coincide on the first write, yet the next readings
differ. This gives a use for the record of the route and a test of what
a proposed extra dimension would have to explain.

[Reader](scalar.py) · [Numbers and windings](scalar.json) ·
[Tests](test_scalar.py) · [Random preparations](HEAT.md) ·
[Controlled paths](README.md) · [Eight channels](EIGHT.md)

## Why ask this question?

In the abelian D2/M2 example, the gauge field in two space dimensions
and one time dimension is dual to a periodic scalar. In the membrane
description this field gives position around the compact eleventh
dimension. Electric flux can correspond to winding. See
[Bergman, Hori and Yi, §3](https://arxiv.org/pdf/hep-th/0002223#page=9).
That motivates looking for a dual variable in *measured* electric
responses. The following finite identity uses only the L0 sphere,
the gain unit, and a trace calibration. No brane, spatial radius or
supersymmetric theory enters the calculation.

## 1 · The exact statement on the smallest sphere

Use the signs of the null vector of the measured ring diagram to orient
the 12 rings consistently. Let $D$ take the 30 electric channels to
outward totals at 20 homes and $B$ take ring values to differences on
the 30 edges. Each row of $B$ has a plus and a minus. On the delivered
contacts $DB=0$, and the ranks are 19 and 11. Thus every real edge
difference of zero divergence is in the image of $B$.

One active origin write advances the reference by $\pi/(6\ln3)$.
Let $f_k$ denote signed gains identified by reciprocal words and set
$J_k=\sum_{r\le k} f_r$. Write $E_k$ for the noiseless location
parameter of the central closing meter and $I_{3,k},I_{2,k}$ for
those of the oriented imaginary triplet and doublet loop meters.
These means need a calibration or a paired contrast. A raw close
includes error.

In an oriented pentagon the right derivative is the transported loop
or its reverse times $6/5$. Each block trace is unchanged by transport
back to the edge. Removing the trace of the full five by five matrix
leaves $(2I_3-3I_2)/5$ in the triplet. With step $1/3$ the
[actual update](../../unison_loom/connection.py) therefore gives

$$
 E_k-E_{k-1}=f_k+B(\phi_k-\phi_{k-1}),\qquad
 \phi_k-\phi_{k-1}=-\tfrac{2}{25}(2I_{3,k}-3I_{2,k}).
$$

The opening has $E_0=0$, and we may take $\phi_0=0$. This projection
holds even when the full link matrices do not commute. In particular

$$
 E_k=J_k+B\phi_k,\qquad DE_k=DJ_k,\qquad
 e^{2\pi i E_{k,e}}=\Psi_{k,a}\overline{\Psi_{k,b}},\quad
 \Psi_{k,a}=e^{2\pi i\phi_{k,a}},
$$

where edge $e$ takes the difference at $a,b$. The last equality uses
integer transfers. Fix one ring phase and propagate the ratios along
a spanning tree. All other ratios are now predictions. For a broken
comparison adding a quarter unit to any one of the 30 channels,
closure fails for every choice of corrupted edge in the test.

For a general spherical triangulation the $6/5$ must be replaced by
$6/m$ on a ring of length $m$. All data here are L0.

## 2a · Can the observer use real, noisy measurements?

Take all 192 [unconditioned settlements](HEAT.md), including the 24
that have no active reading. Apply the formula for $\Delta\phi$ directly
to the **raw first ring meters**. Project with $B$ and take the dot
product with the actual first electric close minus its observed gain.
This uses no port matrices, opening angles, random seeds, or simulator
variables. The two instruments have independent errors. With no
remaining electric response and centred symmetric close noise the
conditional sign is fair. Count once per active sphere.

| At receiver 14 | First 96 starts | Independent set of 96 starts |
|---|---:|---:|
| All delivered comparisons | 66/79 | 70/89 |
| Only 14's own three edges and their rings | 57/79 | 53/89 |
| One-sided tail, all | $5.39\times10^{-10}$ | $2.48\times10^{-8}$ |
| One-sided tail, own | 0.0000513 | 0.0447 |

Both panels had already been inspected for the [different opening
test](HEAT.md). This comparison is retrospective. The local repeat
missed 0.01. The delivered test uses one shared history per sphere.
It detects a force direction. Directly wrapping a single noisy close
would attenuate its first circular moment by $e^{-6\pi^2}$ at variance
three. The following precision requires a different preparation.

## 2a · The compact part and its missing integer

On the seven [signed path controls](runs.py) take half the difference
between opposite sends at common meter errors. Full initial turns,
reversed unit currents and no further transfers through 25 make the
central signal odd. The paired closes give $E$ and the paired imaginary
traces give the increments of $\phi$ independently. On all 175
path/write comparisons the largest error in $E=J+B\phi$ is below
$3.6\times10^{-15}$. Reconstructing from the eleven phase ratios
predicts all thirty with maximum chord error below $2.1\times10^{-14}$.

If the observer uses shortest angular steps, the winding around a home is

$$
 w=D(E-\mathrm{round}(E))=DJ-D\,\mathrm{round}(E).
$$

The closest paired observation to a half-unit boundary is still more
than 0.001 away. The winding vector matches the full charge vector on
**29 of 175** comparisons. All seven first writes have zero principal
winding and nonzero endpoint charges. A change of lift
$(\phi,J)\mapsto(\phi+m,J-Bm)$ for integer ring labels $m$ preserves
$E$. A physical change to the recorded path at fixed $\phi$ can change
$E$ by an integer with **no** change to $\Psi$. Principal winding loses
this distinction.

## Can the scalar predict a later reading?

On the central hold, introduce a conjugate angle $p$, the negative of
the oriented central loop angle. Both initial coordinates vanish. The
following two operations follow by tracing the two central blocks and
using the drift of the same links.

$$
 \phi_k=\phi_{k-1}+0.48\,[\sin(p_k/3)+\sin(p_k/2)],\quad
 E_k=J_k+B\phi_k,\quad
 p_{k+1}=p_k-B^\top E_k/3 .
$$

Equivalently these are successive Hamiltonian shears generated, in
these units, by $\sum_a 0.48[3(1-\cos(p_a/3))+2(1-\cos(p_a/2))]$
and $\|J_k+B\phi_k\|^2/6$. This normalization generates the steps.
It is not a new measurement of physical energy. The scalar prediction
uses the recorded first transfers and the specified hold. The
maximum paired electric error through 25 is below $1.6\times10^{-14}$.
For general noncentral starts the projected trace identity survives,
while this closed sine evolution needs a separate justification.

| Paths with the same ends | Initial maximum phase gap | On write 2 | Log likelihood gain over swapping routes |
|---|---:|---:|---:|
| 1–2 and 1–5–19–9–2 | $<4\times10^{-14}$ | 1.328 | 209.01 |
| Two shortest paths 1 to 12 | $<4\times10^{-14}$ | 1.992 | 341.01 |

Phase gaps use the same reference ring and unit-circle chord. The log
scores are a retrospective comparison on 16 independent known-route
starts per pair, using the noisy electric closes **only on writes 2–25**
at variance three. The swapped predictor keeps sign and endpoints. These
are the same paths as the earlier field experiment. This is an exact
change of variables on that channel, so the original gauge description
gets equal predictive credit.

## 2b · What would justify calling it an extra spatial dimension?

All receivers agree on the integer currents and the meter records.
A period of one gain unit makes the ratios insensitive to every
integer transfer. Any integer harmonic also does. This property alone
neither fixes a radius in length units nor demonstrates physical
motion around a circle. A scalar on the screen with an ordinary
integer current already accounts for these observations.

A stronger test would calibrate the energy of an independently
identified momentum tower and withhold the wrapped energy. In units
$\hbar=c=1$, for pure circle momentum $m_n=|n|/R$ at zero rest mass
in the higher dimension. A wrapped membrane would also predict string
tension $T_1=2\pi R T_2$ for one winding with independently known
membrane tension $T_2$ ([Hanany, Strassler and Zaffaroni, Appendix A](https://arxiv.org/pdf/hep-th/9707244#page=35)).
Only a common scale with an independent tension and stable
excitations could make this comparison. A triangle's charge,
a count of eight directions, and the imposed gain unit supply none
of these calibrations. No gravitational coupling or Standard Model
particle identification is inferred here.
