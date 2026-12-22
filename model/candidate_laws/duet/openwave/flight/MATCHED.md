# A phase at cancellation with matched clocks and payments

**Home 2 can distinguish opposite writings even when both reserve
histories and every ready probability agree.** On the same released
traveller the two movement bills are 1 and −1 in either case. Home 2's
phase contrast is −.436829 in one and −.673187 in the other. Merging
just two labels at 2 erases the distinction from the entire terminal
detector distribution.

[Native branches](matched.py) · [Probabilities](matched.json) ·
[Independent angle calibration](../WORK_PHASE.md) ·
[Duet](../../SPEC.md) remains a candidate. The final law is open.

## 1 · Follow the same hand to cancellation

Use the [funded preparation](../radar/release.py) at $r=10$. The
initial reserve labels in halves are 9 at 0 and 1, 11 at 6, 13 at
16 and 7 elsewhere. Write $e=1$ or $-1$ at 0–1 by a strict comparison
of a vacancy and double in that order or the reverse. For $e=0$ write
at 12–13 and transfer the two spare halves as on the funded blank.
Put a double ($t=1$) or vacancy ($t=-1$) at 6 and its opposite at 2.
The latter participates in reserve questions during preparation.
Use $e_4$ everywhere except 6, where the supplied hand is
$(e_0+u e_3)/\sqrt2$ with $u=1,i,-1,-i$ on separate copies.

Move the sign from 6 to 0. Hold it once at 0 on 0–1, then move it
to 1. Require both ready throughout, work 3 and tag 4 on the newly
single homes. These measurements read the other hand. Both labels
are 10 before the crossing on 0–1. Release after it. Use the following
local matches under the ordinary lottery.

* **Direct.** The next question at both 1 and 2 is a shared load
  question, setting 1 for a double at 1 and 0 for a vacancy. Both
  answer ready and cancel.
* **Wait.** Before the same cancellation require one shared reserve
  question from 1 to 2. Home 1 answers ready and 2 waits.
* **Pay.** As in Wait, with both ready. One half goes to 2.

All named questions after release are consecutive on **both** lists.
Other proposals avoiding both homes can interleave freely. Such a
proposal cannot change the two prices, either hand or the 1–2 seam.
The traveller counts each of its holders' ready answers, including
departure and cancellation. It counts four from approach to cancellation
on Direct and five on Wait and Pay. The analyser at 2 reads the hand
that started at 6. Keep every final work and phase answer.

## 2a · Predict the two contrasts

For a sign $t$ that survives $m$ odd moves up to its first strict
encounter, follow its reserve label from $r_{\rm in}$ to $r_{\rm out}$
at the receiving single. Include in $B$ the net changes at the current
holder on **nonmoving** questions, including reserve payments and face
credits in half units. On an odd move the carried label drops by the
combined price debit $W$ in whole units. On cancellation it rises by
the combined gain $R$. These identities follow from the swap and equal
sharing in [Duet](../../candidate.py). The [phase sum](../ROUTE_PHASE.md)
therefore needs only

$$
  2I=t\left(\sum_{\rm odd}(W-1)+1-R\right)
     =t(r_{\rm in}-r_{\rm out}+B+1-m).
$$

In fact the signed gain $f$ at the lower address changes the squared
edge reading by $1+2ef$ on each crossing, including strict. The
relative upper phase changes by $t\theta ef$, with $\theta=5/18$.
Thus $I$ sums the signed contributions even when the prices change
in between. This compresses the link contribution only. Turns and
filters can still depend on the route.

Here $m=2$, $r_{\rm in}=11$, $B=0,0,-1$ for Direct, Wait and Pay.
The last label is $10+2te+B$. Hence $I=-e$. The movement bills
$1,1-2te$ give an independent check. Omitting the payment adjustment
would change the index on Pay by $t/2$.

Let $C_u=P(0)-P(3)$ at 2 given the match and let $Z=C_1-iC_i$.
Use the angle calibrated by the **oppositely travelling single** at
9–18. For each $t$ and each preparation of the last questions,

$$
 Z_t(e)/Z_t(0)=\exp(-i\theta e).
$$

| Earlier writing $e$ | Direct $C_1$ | Direct $C_i$ | Wait or Pay $C_1$ | Wait or Pay $C_i$ |
| --- | ---: | ---: | ---: | ---: |
| −1 | −.673187 | −.256185 | −.606611 | −.349294 |
| 0 | −.577131 | −.430966 | −.487575 | −.502249 |
| +1 | −.436829 | −.572706 | −.331158 | −.616699 |

The table holds for either probe sign. Reversing $u$ negates each
contrast with the same admission. The equal mixture of opposite
launch phases gives zero. The extra tick changes the raw contrasts
but leaves the angle against the corresponding blank unchanged.
Every $|Z|$ exceeds .69. With fixed calibration and absolute errors
at most .02 in each contrast, the angular error against the blank
is at most $2\arcsin(\sqrt2\,.02/.69)<\theta/2$. That would resolve
all three writings. A common unknown launch angle cancels in the
ratio. A reference that changes with the writing can mimic the effect.

### Why the turns cancel from the comparison

Write $F_g=\exp[\beta(1/2-i)g]$ for the ready factor after dropping
its common price scalar. The middle hold and move use inverse turns
at port 1, which commute with $F$. The first and last turns are
inverses at port 0. The partner stays upper, so the strict sign
multiplies the travelling upper block by −1. Moving that sign and
all link phases to the end leaves the map $U^\dagger F^{3+k}UF$,
where $U$ is the first turn and $k=0$ on Direct, 1 otherwise.

At port 0 the ground projection on the turning triplet ray has
weight $2/5$ from the [port frame](https://github.com/FloatingPragma/observer-patch-holography/blob/f74689009/model/candidate_laws/chime/ports.py).
The fraction outside the ground after the turn is therefore
$\chi=12(1-\sqrt3/2)/25$ for either sense. The two other triplet
levels have equal score 1. Put

$$
 L=1-\chi+\chi F_1^{3+k},\quad A=F_\gamma^{4+k},\quad
 N=1-\chi+\chi|F_1|^{2(3+k)}+|A|^2 .
$$

The terminal work filters summed over their three answers multiply
the interference term by $\eta=(2+2\sqrt{22})/15$. With 2's even
detector convention the absolute prediction is
$Z=-2\eta\bar L A\exp(i\theta I)/N$. All 72 native calculations
agree to $3\times10^{-12}$. This is an arithmetic tolerance.

## Which comparisons really match?

Reverse $e$ and $t$ together at nonzero writing. Across 24 such
pairs the prefix prices, ready probabilities, selected preparation
weights and subsequent admission probabilities agree. At $te=1$,
the two ready answers on Direct have joint probability .746034
given its question. That setting has 13 of 250 slots touching
either home. Admission after preparation is .038794. At $te=-1$
it is .043959. Wait and Pay each require a further specified reserve
setting with two slots out of 250 and their indicated answers.
The receipt gives these admissions separately. The preparation
weights refer to one exact word, about $3.08\times10^{-76}$ on
the written cases. The blank weights differ with $t$, about
$3.07\times10^{-75}$ and $3.49\times10^{-75}$. No frequency of
these preparations in a sample is claimed.

The verifier enumerates the whole terminal instrument. Pooling tags
0 and 3 at 2, while retaining **both** work replies and every tag
at 1, makes each mirrored pair agree to $3\times10^{-12}$. The
loads and settings do differ between those pairs. A contrast
determined by prices and tick counts alone fails. A decoder using
signed histories and the calibrated turns remains possible.

**Conditional 2b.** These are selected records of Duet. The clock
and turn calibration and the initial phase reference are supplied.
The test establishes a travelling phase comparison on these contacts.
It leaves physical wavelength, dispersion and a spatial force open.

Run from the repository root with
~~~sh
python -m model.candidate_laws.duet.openwave.flight.matched
~~~
