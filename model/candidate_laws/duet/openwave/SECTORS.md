# Two lasting labels from one home's ready answers

**Can home 0 recover the same label later without reading a turn,
price or phase?** Yes. Count its first 384 questions, including waits.
Call 362 or more ready answers D and the rest T. Repeat on its next
384 questions. With the law's usual opening hand, the two calls
disagree with probability **below 0.000128**. Apply the same test to
the first windows of two different homes and they disagree with
probability **above 0.49987**. Their questions may overlap.

This concerns settled [Duet](../SPEC.md) at L0 with single loads,
zero seam readings and reserve $Q=3$ (six half-units) everywhere.
The reserve preparation is supplied. The labels refer to the
doublet D and triplet T of the declared hand. The tests predict
how long a distinction in records lasts. They do not infer the
dimensions of the hand from a count.

[Calculation](sectors.py) · [Receipt](sectors.json). Run
`python -m model.candidate_laws.duet.openwave.sectors` from the
repository root. All numbers are probability calculations.

## 2a · A test uniform over past turns

For each home the reading is its own ready count at question 384,
equivalently whether its 362nd ready tick arrived by then. No other
clock enters. After every possible past history the chance of ready
at the next question lies in one of the following ranges for a
preparation in a single block.

| Preparation | Conditional probability at any question |
| --- | --- |
| T | $e^{-3/16}\le p\le e^{-2/16}<0.883$ |
| D | $p=e^{-(3-\gamma)/16}>0.976$ |

All load comparisons are quiet. The reserve floor and stable faces
keep prices fixed. Ready and wait filters preserve both blocks, as
do all six signed turns at a home. The doublet has one common score.
The triplet can mix its two scores on every turn. For example, start
0 in $e_0$ and take a successful positive quiet turn. Its next ready
probability is 0.829029 after 0–1 and 0.832468 after 0–6.

Use one fresh uniform number for each local answer. Comparing it with
0.883 instead of the conditional probability can only add ready answers
on T. Comparing it with 0.976 can only remove them on D. Thus ordinary
binomial tails bound both errors even when turns depend on previous
answers. The code evaluates these bounds as rational numbers.

| Window | Call D on at least | T called D | D called T |
| --- | ---: | ---: | ---: |
| 384 questions at the floor | 362 | <0.000054 | <0.000074 |
| 4608 questions after the strict preparation below | 4152 | <0.000055 | <0.000059 |

These bounds include all future turns. Conditioning afterwards on a
successful turn can select ready answers and invalidate the count.
Every finite answer string remains possible from either preparation.
In growing prefixes the error at any fixed fractional threshold
strictly between the bounds falls exponentially, so the calls eventually
stabilize almost surely. Fixed-width windows can still make mistakes.

## 2b · Same home versus another home

The usual opening hand has weight one half in each block. For any
settled record, its operator $K$ preserves the two blocks. Therefore
$K^\dagger K$ has no cross term between them. This holds for joint
records as well, since every branch acts separately at each home.
The entire outcome law is reproduced by independently choosing a
block once per home with the opening weights and using the corresponding
normalized projection. This is an equivalent prediction for the records.
It requires no additional draw in the executable.

**Could a sharp exchange comparison weigh the hand independently?**
Give homes 0 and 1 the product preparation $(e_3,e_3)$ or $(e_3,e_4)$,
leaving the rest unchanged. A hypothetical measurement of
$(I-\mathrm{SWAP})/2$ would give the odd answer with probabilities
zero and one half. Every settled Duet report has the same joint law
in both cases, for arbitrarily long histories. Both hands stay in D,
and all their ready probabilities agree. Thus the settled records
cannot reconstruct even this one exchange cost without an additional
measurement. This comparison concerns the opening product rays.

In that comparison two calls at one home can disagree only if at
least one misreads its block. Their probability of disagreement is at
most the sum of the two tabulated error bounds, by averaging over the
equal opening weights. At two homes the underlying labels differ with
probability one half. The same error bound applies to a departure from
that comparison. Observers can compare their two calls after exchanging
reports. No simultaneity or time of delivery is assumed.

**Direct check over all turns.** In a separate preparation keep the
usual opening at 0 and set all other hands to $e_3$. Their ready
probability $p_D$ is then constant. Conditional on 0 answering ready,
each of its six possible turns has weight
$(0.65/60)p_D/(11/80)$, where $11/80$ is the chance of any question at
0. The rest apply the ready filter alone. Sum this channel and the wait
filter into bins by number of waits. Carry each first verdict's
unnormalized output into the second window without a reset. The joint
probabilities give disagreement **0.00006484**. This check uses the
actual turn mixture. The bounds above also allow other neighbours.

## 1 · Which labels survive all turns?

At every home the incident ports are 0, 1 and 5. Each signed pulse
has distinct eigenvalues $1,e^{i\pi/6},e^{-i\pi/6}$ up to interchange.
Its two nontrivial spectral projectors are the rank-one $P_i,Q_i$
in [Chime](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py). A subspace invariant under every
signed turn must reduce each projector. Within each block the rays
for these three ports have nonzero pairwise overlaps. Direct substitution
gives

$$
\det\nolimits_T(P_0+P_1+P_5)
=2[(1-1/\sqrt5)/2]^3>0,\qquad
\operatorname{tr}(Q_0 Q_1)=(1-1/\sqrt5)/2 .
$$

Thus the three $P$ rays span T and two $Q$ rays span D. A reducing
projection must put each ray wholly inside or outside its range.
Nonorthogonal rays must go together. These are the only two minimal
common invariant subspaces of the **one-home turns**. This statement
leaves composite excitations open.

**Coherence.** Opposite relative signs between T and D give identical
settled records forever. Even within D, readiness alone cannot recover
a polarization. For a model bound on the remaining coherence write
$w$ for the posterior D weight on a history and $\rho$ for the
conditional hand. Twice the trace norm of the cross block is bounded
by $2\sqrt{w(1-w)}$. Averaging over the next answer multiplies this
last quantity by

$$
\sqrt{p_Tp_D}+\sqrt{(1-p_T)(1-p_D)} .
$$

The factor is largest at the nearest allowed rates. It is below
0.9814 at the floor and 0.9984 after the strict preparation. Its
power over the corresponding window is below 0.001 in each test.
This bounds mean conditional coherence. Readiness cannot decide
between the coherent opening and a mixture with the same blocks.

## Can Duet itself prepare the labels?

On the zero-seam sphere with all singles, finite records from the
usual opening never give an exactly pure block. Both filters have
full rank. Moreover $De=a-a_{\rm opening}$ for incidence $D$, so a
strict cancellation starting with unequal loads cannot finish at
zero seam readings with all loads single.

Use a second opening, with vacancy 0, double 1, all other loads
single, all prices at the floor and every hand at its usual opening.
Keep a common first question at 0 and 1, an accepted strict load
comparison with setting 1, work 3 at both homes and phase 4 at 1.
The [receipt](sectors.json) includes the probability from release of
each branch at 0. Phase 1 or 2 prepares T and phase 4 prepares D,
with joint probabilities 0.00005309 and 0.00002991 respectively.
Phase 0 or 3 prepares $(e_0\pm e_3)/\sqrt 2$. Both signs have the
same future answer law. The code checks this through three turns
and a wait.

The unit seam left at 0–1 is stable. Two spare reserve halves can
move freely. Hence $3\le Q\le4$ and $p_D\ge e^{-(4-\gamma)/16}>0.917$.
The longer test above starts at the next question, hiding all
preparation labels and prices. It applies to every subsequent
reserve history without selecting future payees.

## Which particle tests use this comparison?

* **OW-04.** This is persistent local memory. On single loads there
  is no transfer of the identified hand. With a [surviving sign](row_04/MOBILE.md)
  both labels travel. The [mobile reserve pulse](row_04/README.md)
  is a separate excitation.
* **OW-10 and OW-11.** The two stable labels and three score entries
  supply neither three flavour transitions nor three charged mass
  minima with ratios $1:207:3477$. The [particle paper's family
  argument](../../../../paper/deriving_the_particle_zoo_from_observer_consistency.tex#L1346)
  concerns a different symmetry test. [`NeutralFlavourReadout.recover`](../../../../Lean/Screen/NeutralFlavourReadout.lean#L53)
  requires three survival readings with calibrated phases. A next
  test needs three tagged channels and a held conversion probability
  after propagation.
* **OW-24 and OW-25.** A change of inferred block is compatible with
  counting error. Neither birth of daughters nor a neutral product
  follows. Test coincident releases with a parent-specific energy and
  charge balance against ordinary reserve motion.
* **OW-31.** A turn can change the lower readiness rate. To infer
  hydrogenic levels, identify a bound preparation and predict a further
  transition from separately calibrated energy and frequency readings.
