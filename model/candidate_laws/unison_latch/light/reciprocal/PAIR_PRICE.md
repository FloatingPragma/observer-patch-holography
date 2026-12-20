# Can the fair split set the quantum phase?

**One additional condition would fix two choices in Latch.**
Require the same correlation per unit of mean central impulse for
an odd split and a strict repair. For the register specified below,
this forces equal weight in the two blocks of the opening hand
and a joint phase of $\pi$ up to local phases. The choice of
register is a physical hypothesis. Counting the entire journal
gives a different answer.

[Actual rule](../../RULE.md) · [Reader](pair_price.py) ·
[All comparisons](pair_price.json) · [Tests](test_source.py) ·
[Related sign at home 49](WITNESS.md)

## 1 · What the repair pays

Take the first active write. Let the appointment be the **first
for both homes**, with the rest of the sphere already carrying
both a vacancy and a double. The service is then eligible for
every input pair. The [first appointments](../../../unison/candidate.py)
depend on the ballots and adjacency. Let $a,b\in\{0,1,2\}$ be
the incoming loads, $n=|a-b|$, and $f$ the gain at the first end.
At fixed incoming loads and unordered offers the two assignments
of offers are equiprobable. The [split](../../RULE.md) gives

$$
 \mathbb E f=(b-a)/2,\qquad \mathbb E f^2=n/2,\qquad
 W=f^2/12,\qquad \mathbb E W=n/24 .
$$

Here $W$ uses the [kinetic normalization](../../LOOPS.md) of
the central impulse at zero incoming field. At nonzero central
reading $m$ the signed change also includes $2mf/12$. The
quadratic term alone excludes this cross term, probe supply
and the cost of circulation. The two odd branches pay different
amounts. The equation for the mean applies before the draw.

## 2a · Which correlation?

Use the two outgoing loads and their transported quantum hands
immediately after this encounter. Undo the known local port and
link turns in each outgoing frame. Retain neither the answer
about offer order nor any additional copy of it in this register.
The full journal still has both offers. The proposed quantity
$I=S(L)+S(R)-S(LR)$ is the mutual information of these two
specified outputs at fixed inputs and unordered offers.

Consider identical opening hands in a pure superposition of one
triplet ray and one doublet ray. The free turn preserves the
weights. Keep Latch's local actions and swap, and allow arbitrary
phases constant on the four joint blocks of a strict encounter.
Local phases and an overall phase leave just
$\phi=\phi_{TT}+\phi_{DD}-\phi_{TD}-\phi_{DT}$.

| Incoming difference | Outgoing loads | Correlation in nats |
| --- | --- | ---: |
| 0 | fixed and equal | 0 |
| 1 | two complementary fair assignments | $\log 2$ |
| 2 | two singles | $2h(\lambda)$ |

The first two cases leave a product of identical hands after
compensation, even when they swap. In the third case let the
incoming doublet probabilities be $p,q$. The matrix of pair
amplitudes, up to the swap and local phases, is

$$
 M=\begin{pmatrix}
 \sqrt{(1-p)(1-q)}&\sqrt{(1-p)q}\\
 \sqrt{p(1-q)}&e^{i\phi}\sqrt{pq}
 \end{pmatrix}.
$$

Here $\lambda,1-\lambda$ are the eigenvalues of $MM^\dagger$
and $h$ is binary entropy in nats. The joint hand is pure.
If $I=k\,\mathbb E W$, the odd row forces $k=24\log 2$ and
the strict row requires $2h(\lambda)=2\log 2$. Hence

$$
 \tfrac14=\lambda(1-\lambda)
 =4p(1-p)q(1-q)\sin^2(\phi/2)\le\tfrac14 .
$$

Equality requires $p=q=1/2$ and $\phi=\pi$ modulo $2\pi$.
This proves necessity and sufficiency in this class. The
[Lean arithmetic](Source.lean) checks the conversion of the
prices. The determinant and choice of outputs are separate.

**A control on what gets counted.** With an order bit copied to
both sides, mutual information becomes 1, 1 and 3 bits. Conditioning
on the order first gives 0, 0 and 2. The proposed 0, 1 and 2 can
also be computed while keeping the journal. Add the entropy of
the gain at fixed inputs and unordered offers to the conditional
hand correlation given the order, for these preparations. A
binary detector on each side can report at most one bit of
classical mutual information. The two bits in the last row
refer to the correlated quantum description *before* sharp
readout. The [law](../../law.py) reads both members of each
strict pair and resets the measured hands.

## 2a · Remove an arbitrary load price

On the restricted [929 panel](SKY_SOURCE.md) one end of each
contact used for the agreement bit is a single and the other is
vacant or single. There the equality bit equals $a+b-1$. A
term proportional to total load can change its assigned price
without changing any transfer cost.

Instead take a pair drawn from two levels $0,j$ and vary its
four probabilities in order $00,0j,j0,jj$ along
$(1,-1,-1,1)/2$. This increases agreement at unit rate while
preserving both marginals. Every additive input price cancels,
as in the [agreement comparison](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/AgreementEnergy.lean).
At the [ordinary product reference](../../law.py) the weights
are $(1,5,5,25)/36$ for $j=1$ and uniform for $j=2$.

| Variation | Mean $W$ slope | Mean conditional $I$ slope at $\pi$ | Load-word entropy slope |
| --- | ---: | ---: | ---: |
| $j=1$ | $-1/24$ | $-\log2$ | $-\log2$ |
| $j=2$ | $-1/12$ | $-2\log2$ | 0 |

The incoming entropy derivative vanishes at a product law with
fixed marginals. The recorded load word includes both inputs
and outputs. It adds one fair bit on odd totals alone. Retaining
the offer order on *every* branch gives zero slope in both rows.
Thus the phase criterion cannot be identified with a first law
for the entire word entropy.

## 2a · Compare the prediction with actual reports

Receiver 8 uses the [14 ordinary settled histories](SKY_FLUX.md)
after delivery, on each origin's first active write. One local
free interval is $\pi/(6\log3)$ in the stipulated calibration.
These are retrospective readings of existing L1 and L2 runs.
No new settlement or fitted detector enters.

* For each pair of offers put $x=(l+h)/2$, $d=(l-h)/2$ and
  $r^2=x^2+d^2$. From the close $c$, reported gain and entrance
  loop gradient $G$ read $x'=c+G/3-f$. The calibrated ray loss
  $1+r^2-r^2(x'/x)^2$ matches $f^2$ within $2.48\times10^{-13}$
  on all 2,400 contacts. No $x$ vanishes here. This tests
  consistency with the [entrance calibration](OPENING_LABEL.md).
  An independent work measurement is still needed.
* There are 265 mutual first encounters with all 13 legal words
  represented. On L1 202612922 alone, 6–7 gives word 0, 49–69
  gives 40, 1–25 and 8–12 give 10 and 12, 50–53 and 70–71
  give 28 and 30. These supply both odd branches in both
  directions for the first rectangle. The second uses 24–62 and
  77–79 for strict words 22 and 58. Word 80 occurs elsewhere.
  This is coverage of outcomes across different pairs. The
  weights and derivatives in the table are analytic.
* Include every strict encounter in the first active write.
  Follow each pair through the recorded transfers to its two
  final sites. Compose the individual turns on the two block
  columns and use the native settings at those sites to forecast
  the four joint outcomes. Only then compare the recorded
  settings and signs. The [independent L1 reader](native.py)
  agrees on all 42 L1 pairs. L2 supplies 31 more. On 922 the
  77–79 pair finishes at 72 and 79, with signs $-,+$.

The table gives summed log probability of the actual signs
under $\pi$ minus that under each alternative, in nats.
All predictions use the same paths. The last three preserve
each individual site's probabilities exactly.

| Alternative | All 73 | Both homes meeting first, 14 |
| --- | ---: | ---: |
| Zero joint phase | 48.588 | 2.144 |
| $+\pi/2$ | 9.544 | −1.081 |
| $-\pi/2$ | 17.738 | 2.841 |
| Fair mixture of 0 and $\pi$ | 8.792 | −0.302 |
| Independent signs with the same marginals | 4.889 | 1.056 |
| Remove block interference at lower final address | 4.436 | 1.127 |
| Remove block interference at higher final address | 3.806 | 1.568 |

The last two controls discard the cross term between the two
rows or columns of $M$ before local projection. Both give
separable mixtures. The native signs have mean predicted
classical mutual information 0.02093 nats across all pairs
and 0.03604 on mutual first pairs. The latter subset favors
two alternatives over $\pi$. The larger comparison tests the
phase rule across a wider domain. Neither comparison establishes
the proposed selection principle, uniquely identifies the phase
or rules out arbitrary classical accounts of these signs.

## 2b · What this leaves open for gravity

Even a perfect confirmation of the pair gate would leave a
choice of regional entropy, an independent calibration of work,
a clock and the [area response at matched volume](CONTRACTION.md).
The [field-source test](SKY_SOURCE.md) shows why substituting a
positive field cost for the missing regional comparison can
give the wrong sign. A next test must keep the work readouts
and the later phase contrast on the same preparation.

From the repository root, run

    python -m model.candidate_laws.unison_latch.light.reciprocal.pair_price
    python -m pytest -q model/candidate_laws/unison_latch/light/reciprocal/test_source.py
