# What would a conserved clock cost?

**A quiet comparison can change a predicted clock reading even when both
homes agree that neither load moved.** The two existing preparations on
Latch 202612929 give an opposite change of the measured-generator
probability at a subsequent quiet contact, conditional on the hand model.
They give no independent measurement of its price. These comparisons
constrain the next step toward one source for gravity.

[Exchange](EXCHANGE.md) · [Entropy and reference](DEDUCTIONS.md) ·
[Fixed-volume test](STATIONARITY.md) · [Law](../../RULE.md)

## 1 and 2a · A comparison that survives transport

Use the two existing [settlements](reservoir.json.gz) `9/0/0/0` and
`9/0/0/1`, at L1 on opening 202612929. They differ only in the two
offers exchanged at contact 61 on the first active write. The local
order at home 11 is 9, 8, 10. Home 10 has not yet had another
encounter when it meets 11. Both homes record 40 at contact 68.
Home 11 records 40 at all three encounters. Neither home reads or
resets its hand on this write. Use their own ordered encounters and
the supplied free-turn reference $\pi/(6\ln 3)$ per active write.
There is no assigned duration between the three encounters.

The [tapes](reservoir.npz) give the following comparisons. All offers
are in the lower home's orientation. The angles are predictions of
the declared [powered scatter](../../../unison_clasp/law.py#L39),
with zero entering electric meter, zero transfer and $x=(l+h)/2$,
$d=(l-h)/2$:

$$\alpha=\frac{d}{\sqrt 3}\sqrt{1+\frac{1}{x^2+d^2}}.$$

| Contact and port | Lower offer $l$ | Higher offer $h$ | Ordinary angle | Reversed angle |
|---|---:|---:|---:|---:|
| 63, port 5 | 2.10824070 | 2.16287538 | −0.0174149062 | −0.0174149062 |
| 61, port 1 | 3.58277713 | −1.75393143 | +1.634525328 | −1.634525328 |
| 68, port 0 | −0.41959185 | −3.55163694 | +0.972267524 | +0.972267524 |

The pair of offers in the middle row is written in ordinary order.
Reversing that order changes the sign of its angle. At all three
contacts home 11 receives the inverse port turn. Let $v$ denote the
probability amplitude supplied for the opening single hand after its
free turn, $P_p(t)$ the unitary port turn of angle $t$ and $G$ the
Spindle generator. From the recorded offers the model predicts the
incoming probability amplitude for an analyser at 11 before 68 as

$$v_\pm=P_1(\mp|\alpha_{61}|)P_5(-\alpha_{63})v.$$

Here $+$ is the ordinary offer order. The port-1 turn preserves the
generator probabilities. The following inverse port-0 turn gives
the prediction

$$D_{11,\pm}=v_\pm^*\left[P_0(-\alpha_{68})^*G P_0(-\alpha_{68})-G\right]v_\pm.$$

At 10 the same calculation uses $v$ and $+\alpha_{68}$, in both
preparations. The generator represents a three-answer analyser with
scores $0,1,(3+\sqrt5)/2$ on the axial, transverse and doublet
outcomes respectively. Consequently the calculated changes are
predictions for differences in its mean scores. The analyser is
specified here as an independent comparison to establish.

| Reading | Ordinary | Reversed |
|---|---:|---:|
| Predicted mean generator score at 11 before 68 | 1.6696734832 | 1.6696734832 |
| Predicted score change at 11 | −0.0389762919 | +0.0644651859 |
| Predicted score change at 10 | −0.1831188336 | −0.1831188336 |
| Predicted pair change | −0.2220951255 | −0.1186536477 |
| Recorded electric close at 68 | −1.9201186272 | −2.2554780673 |
| Radial debit given the recorded zero transfer | 0 | 0 |

The doublet probability is unchanged in this coherent calculation,
so a calibrated axial analyser alone would resolve the change of
mean score, with opposite sign. The predicted pair contrast is
**+0.1034414778** units of $G$ between the preparations. The field
close already differs. In the executable law its change follows
from the altered initial link at 61 and the loop gradient, and
the field update receives only links, gains and the gradient.
No incoming hand enters this update. Thus the actual recorded
close cannot be credited as independently measured recoil from
the hand. There is no axial measurement at 68 in these archives.
The table contains retrospective analytic forecasts and actual
delivered words and closes. It adds no new settlements.

If the generator is a calibrated energy with conversion $k$, a
closed comparison between the same two cuts, including field,
apparatus and any other carriers, requires the other energy changes
in the reversed preparation minus those in the ordinary preparation
to be $-0.1034414778k$. The radial debit alone predicts zero. The
field backgrounds also differ, so these two histories cannot isolate
a hand-dependent recoil without the background and controller
account. The opening intervention supported by Latch rotates only
the relative doublet phase, which leaves every pre-contact generator
score unchanged on 63. It cannot supply that independent control.

The tape offsets are 0 and 6. The two receipts supply matching
histories for all 80 recipients. SHA-256 of `reservoir.npz`:
`cd68fb1b609b9cd0ad57cc2a8f054bf4384b6a1dcb01fba24844dde00c7ca190`.
SHA-256 of `reservoir.json.gz`:
`766039aad34fc01645a4dd9e77aec84f35dca972353e2e2f9e1a52924ccb2f11`.

## 1 · Conservation across the ports actually used in Latch

The [three installed port turns](../../../unison_weave/law.py#L17)
are already sufficient for a constraint. Suppose an identical
fixed Hermitian score $K$ at each home measures an additive closed
quantity, for all input preparations of each quiet opposed turn.
Suppose each direction is available at a nonzero angle modulo
$2\pi$. The pair mean is conserved for arbitrary independent
preparations exactly when each local turn separately preserves
$K$. To see this, vary one preparation while holding the other
fixed. The Hermitian difference $P^*KP-K$ must be a scalar, whose
trace is zero. Hence $K$ commutes with each available turn and
its spectral projectors (choose angles other than multiples of
$\pi$ so the two nontrivial eigenvalues are distinct).

Write $c=1/\sqrt5$. In the [port construction](../../../chime/ports.py)
the triplet direction vectors of ports 0, 1 and 5 have pairwise dot
product $c$. Their complex rank-one projectors have pairwise overlap
$(1+c)^2/4>0$. Their sum on the triplet has determinant
$(1-c)^3/4>0$. Indeed the real symmetric dyad sum has eigenvalues
$1+2c,1-c,1-c$, and the sum of the three cross-product matrices
rotates the last plane with magnitude $\sqrt{3+6c}$. Substitution
in the displayed projector formula gives this determinant. Thus
the three rays span the triplet. Commuting with their projectors
makes each ray an eigenvector, and their nonorthogonality forces
the same eigenvalue. The two doublet rays at ports 0 and 1 span the
doublet with overlap $(1-c)/2$ strictly between zero and one. The
same argument applies there. The triplet projectors annihilate the
doublet and span the triplet, so no off-block term can commute with
all three.

The only scores satisfying this universal closed-pair requirement
are therefore $aI_3\oplus bI_2$. Every declared coherent operation
preserves or transports the block weights. The ordinary opening
and resets prepare equal block weights, so such a score has mean
$(a+b)/2$ on each unconditioned hand through the coherent part of
the 929 encounter. It generates no intra-triplet clock difference.
The supplied Spindle phase with its two gaps therefore requires
a different conserved quantity or independently accounted work.
This implication uses universality of the preparation comparison.
The archived analyser and input preparations do not constitute
tomography on the entire five-level algebra. A restricted input
family, a reference transported with the clock, interaction energy
and a driven clock remain compatible with the records.

## 2a · A finite restriction on an additional payment reading

The following conditional implication uses **observer comparisons**.
Take two experimentally preparable nonorthogonal quantum inputs,
with overlap $s\ne0$ determined by a calibrated interference test.
Require that both outgoing hands reproduce the exact probabilities
of the same reversible unitary transport on a tomographically
complete set of analysers, and that an auxiliary meter is prepared
independently of the choice of input. A quantum instrument recording
the meter and preserving those two pure output descriptions cannot
give different meter probabilities for the two inputs.

For a proof, write the instrument by its Kraus operators $A_{mr}$,
where $m$ is the recorded meter outcome and $r$ sums over any
unreported refinement. For each input $v_j$ the pure output
condition gives $A_{mr}v_j=c_{mr,j}Uv_j$ for all $m,r$.
Trace preservation implies

$$s=\sum_{mr}\langle A_{mr}v_0,A_{mr}v_1\rangle
  =s\sum_{mr}\overline c_{mr,0}c_{mr,1}.$$

The two coefficient vectors have unit norm. Since $s\ne0$, their
inner product is one, so they coincide. In particular each meter
probability $\sum_r|c_{mr,j}|^2$ is independent of $j$. Any score
assigned to its reading has equal mean on the two preparations.

Thus an input-dependent payment for different changes of the hand's
calibrated generator, with independent initial apparatus and closed
additive accounting, would require a distinguishable departure from
the exact reversible hand predictions. One may instead retain an
interaction term in the weighing, allow a reference/initial apparatus
that varies with the preparation, or restrict to distinguishable
inputs. The two 929 histories have a different surrounding link, so
they do not establish the independent-apparatus hypothesis. This
finite implication gives a discriminating control for a future
proposal that adds a meter while promising unchanged hand predictions.
It does not require direct access to an unrecorded simulator variable.

## 2a and 2b · Which modular quantity can these clocks identify?

On the measured first-contact alphabet at 8 the two quiet signs
have reference probabilities $0.3$ each and the two incident signs
$0.2$ each. If they label central sectors of the regional observable
algebra, write its faithful reference as $\bigoplus_j w_j\sigma_j$,
where each $\sigma_j$ is normalized. The modular transformation of
any allowed sector-preserving observable is independent of $w_j$:

$$\bigoplus_j (w_j\sigma_j)^{it}O_j(w_j\sigma_j)^{-it}
 =\bigoplus_j\sigma_j^{it}O_j\sigma_j^{-it}.$$

Consequently even perfect within-sector clock reads cannot identify
the central contributions $-\ln w_j$ to the modular score. At the
already selected reference the incident-minus-quiet offset is
$\ln(3/2)$, giving the classical entropy derivative
$\tfrac12\ln(3/2)$ along the $q$ path. The known sector derivative
would be supplemented by conditional hand-entropy terms if those
are part of the physical ball. If the sector labels are coherently
interconvertible by allowed measurements, one must instead
establish the larger algebra and its interference comparisons.
The immutable classical journal alone does not exhibit those
comparisons. An actual relative clock calibrated within a recorded
branch and a preparation frequency supply different information.

There is a second finite check of the proposed region. The five
possible pairs $(W_8,W_{37})$ of the two first words are
$(40,40),(30,40),(28,40),(40,30),(40,28)$. Any deterministic label
computed separately from each word and agreed on every pair is
constant: 40 at either reader is compatible with all three words
at the other. On the equal five-answer reference, the least error
for 37 to infer 8's incident bit from its own first word is $1/5$.
The two local first words alone therefore supply no shared sector
that distinguishes incident from quiet. They do supply the measured
conditional multiplicities. The copy of the 8–11 encounter shared
by both participants or a later delivered overlap can carry more.
The physical region and its two complementary readers need to be
identified before promoting one multiplicity to area.

### A shared first law for the two participants of 61

Use the actual reciprocal words of 8 and 11. Each participant can recover both
entering and both leaving loads from its own first encounter with
the other. From those readings define the pair score
$Q=(a-1)^2+(b-1)^2$, and keep the measured offer direction $Y$.
In all 40 delivered histories the two participant words agree on
the event after reversing their order. The pair score is the same
before and after the encounter. Read 8's first word and 11's second
word on their respective local visit lists.

| $Q$ | Offer direction $Y$ | Word at 8 | Word at 11 | Count |
|---:|---:|---:|---:|---:|
| 0 | 0 | 40 | 40 | 12 |
| 0 | 1 | 40 | 40 | 12 |
| 1 | 0 | 28 | 12 | 8 |
| 1 | 1 | 30 | 10 | 8 |

For these recorded sectors, $-\ln p_*(Q,Y)=-\ln(0.3)+Q\ln(3/2)$.
By the finite Shannon derivative, **every normalized tangent** of
this four-answer reference satisfies

$$\delta H(Q,Y)=\ln(3/2)\,\delta\langle Q\rangle.$$

This is a finite first-law pairing for the *specified classical
record algebra*. It needs no sign-averaging or flux inversion:
the same pair score is read independently at each participant
and the incidence-unmoved case 30 is distinguished from quiet
40. It applies also to tangents among equal-probability sectors,
including the quiet reversal. Under the actual fair $q$ mixture
this equals $\tfrac12\ln(3/2)\,\delta q$. The records close the
classical measured-generator identity on this ensemble and show
its exact conservation during contact 61. They do not establish
that every normalized tangent is a realizable physical variation.
The [full exterior report comparison](STATIONARITY.md#which-other-measurements-change-the-answer)
counts $(12,12,8,8)$ completions when retaining these four sign-complete
answers. Its mean log count therefore has derivative
$-\ln(3/2)\,\delta\langle Q\rangle$ at fixed reader and reference.
Both information identities apply on the same ensemble. That
exterior comparison uses the shared sign of 8–11, available at 11
outside the one-home reader at 8. If both homes are assigned to the
interior of the same physical ball, independent exterior access to
that sign or an equivalent completion distinction must be checked on
the relevant cut. Access after full delivery gives the statistical
count but does not itself identify a proper area or a complementary
regional algebra.
For a proposed ball which contains both participants, this is a
candidate source contribution with a known calibration in nats.
The actual ball geometry, the conditional hand entropy, conversion
to independently weighed regional energy and the regional kernel
still need to be measured or derived. In particular conservation
at 61 alone cannot account for strict repairs at other encounters.

The measurement gives a definite **conditional clock prediction** in
the [existing static optical chart](CONTRACTION.md). If the measured
completion contrast is the area in units $\eta$, the region is a
surveyed ball at fixed volume, and its proper clocks have the
independently established optical geometry of that chart, then
write $v$ for the change in log clock rate relative to 8 per unit
change in $q$. The fixed-volume comparison requires

$$2A_0\langle v\rangle_{\rm rim}-6c_LV_0\langle v\rangle_{\rm ball}
  =-\frac{\ln(3/2)}{2\eta}.$$

Here the ball's reference area $A_0$, volume $V_0$ and radial
mean-curvature factor $c_L$ are independently calibrated readings
in that description. An observer recording exchanged clock signals
at the rim and in the interior could test the weighted relative-rate
contrast. The implication is exact to first order in the stated
chart. A fixed-volume round rim also gives
$\delta(C^2)=-\pi\ln(3/2)\,\delta\langle Q\rangle/\eta$ for its
great-circle length $C$. This links an already measured score to an
explicit clock or ranging comparison once its missing physical
capacity premise holds. The current six L1 histories do not resolve
that premise. One must not set the rate or area from the right-hand
side and call the resulting chart a new measurement.

If a permitted variation only reweights the two equal-probability
quiet signs at the reference, its first classical entropy change is
zero. A variation of a real preparation rather than a retrospective
regrouping must be established, including control costs. With fixed
conditional entropies and the same physical region and volume, the
first law would require the corresponding conditional weighted
stress scores to agree. The quiet reversal of 61 supplies a specific
control for this implication, since its first word agrees but later
measured readings differ. Equality of physical energy is still open.

The [finite entropy first law](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean)
requires the bulk modular pairing, including any central load-sector
offset, and the separate edge differential. An independent regional
weighing and the surveyed kernel must reproduce that same entropy
derivative. A second radius fixes another weighted moment of the
same source. The [fixed-volume area implication](STATIONARITY.md)
then requires a calibrated rim response. The existing
[clock chart and zero-contraction alternative](CONTRACTION.md)
fit the present readings. A finite Einstein residual bound with
the corresponding regional premises, followed by the operational
clock or trajectory implication, is the target, including when the
predicted gravitational response is too small for a local detector.

## 1 and 2a · Independent load-score and current cuts

The other team's proposed first-contact score for the opening ratio
1:5:1 comes from the logarithms of the three measured load-frequency
weights. For a whole cut of local records define $L=\sum_i(a_i-1)^2$,
where $a_i$ is the load recorded by home $i$ on that cut. This count
can be read from the first and last words of each local active write
after the histories agree. A strict repair of 0 and 2 to 1 and 1
decreases $L$ by two. An odd split, with or without transfer, leaves
it unchanged. Thus if $b$ is the number of distinct strict encounters
between the two cuts, $L_{\rm in}-L_{\rm out}=2b$ exactly. This
identity follows immediately from the full pair outcome alphabet.
The first-write central radial debit, given zero entering electric
meter, is instead $m/12$ where $m$ counts all transferred units.
Strict repairs are among these units but odd exchanges also count.

The existing 40 archives demonstrate that neither of these two
measured scores fixes the other. Decoding the incoming digit of
each home's first word, and outgoing digit of its last word, gives
the following first-write cuts (same $L_{\rm in}=17$, with matching
histograms). Each strict pair is counted once from reciprocal words
22 and 58. Count a change of the local load once per pair.

| Preparation | Strict pairs $b$ | Units moved $m$ | $L_{\rm out}$ | Radial debit |
|---|---:|---:|---:|---:|
| `9/1/0/1` | 3 | 25 | 11 | 25/12 |
| `5/1/0/1` | 3 | 24 | 11 | 24/12 |
| `21/0/1/0` | 3 | 27 | 11 | 27/12 |
| `69/1/0/0` | 2 | 27 | 13 | 27/12 |

The first two use matching offer orientations and draws. The last
two compare equal radial payment at different strict loss with
different offer orientations. The identity for $L$ holds on every
first write of all 40 receipts. Each home contributes its own first
and last load word. These cuts do not assert simultaneous proper
time across the sphere. $L$ and $m$ are integer record scores; their
physical energy units and local regional stress remain to establish.
The radial debit is the price taken from the prepared offer ray for
the electric kick, not a recorded debit from the load penalty. Thus
even perfect inverse reconstruction of gains does not establish
that conversion. To assign the opening modular load weights an
energy, identify where the loss of $L$ at a strict repair is received
and calibrate the corresponding comparison on odd exchanges.

## Adjacent results that isolate these premises

Connes and Rovelli's [thermal time](https://arxiv.org/abs/gr-qc/9406019)
uses the modular flow of a specified algebra and reference. The
calibration to a physical clock is a separate hypothesis here.
Casini, Huerta and Myers obtain the regional stress kernel on a
[conformal vacuum ball](https://arxiv.org/abs/1102.0440).
Jacobson's [entanglement equilibrium](https://arxiv.org/abs/1505.04753)
requires the entropy of a specified small ball at fixed volume.
Harlow's [operator-algebra complementary recovery](https://arxiv.org/abs/1607.03901)
uses a reconstructible algebra and its complement to identify an
area operator. Perlick's [radar construction](https://arxiv.org/abs/0708.0170)
requires a ranged clock and identified light legs. In causal sets
[causal order and volume](https://mathweb.ucsd.edu/~dmeyer/research/publications/SpacetimeCausalSet/SpacetimeCausalSet.pdf)
require a continuum correspondence and a counting density. These
are useful ways to obtain the missing comparisons. None identifies
the native Latch measurements with those assumptions by itself.

## Decision for the next discussion

Retain Latch as the small comparison. The first unresolved implication
is that the measured hand and load-sector scores represent independently
conserved regional work in the one physical modular algebra. Ask which
existing field and apparatus comparisons could independently identify
the $0.1034414778k$ contrast at 68, and whether a quiet sign at 61
could vary the same weighted source at fixed volume. A driven phase
with equal local-load entropy and independent loop response fits the
current records. Resolve the independent work and region identification
before proposing extra memory or another repair. No inference about
particle spectra, new law or OpenWave standing follows.
