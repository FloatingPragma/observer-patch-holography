# Does a wait advance the phase?

22 December 2026 · Duet L0 · 1 and 2a · OW-03 and OW-30

**A ready answer gives the same .0625 radian phase step on either
side of a refund. A wait gives zero.** The probabilities of getting
a ready answer change. These readings use the same sharp launch and
free moves as the [two-visit calculation](visit.py). This test selects
short continuations in the journals to isolate one answer at a time.

| Where the sign is tested | Ground ready | Excited ready | Ready angle | Wait angle |
|---|---:|---:|---:|---:|
| At 6 after launch | .8290291 | .8824969 | .0625000 | .0000000 |
| Back at 0 after refund | .8035226 | .8553453 | .0625000 | .0000000 |

Both signs give this table. The measured ratio of excited to ground
rates predicts the ready angle via its natural logarithm on each
visit. The decoder fits these two quantities separately. No port,
price, sign, hold frequency or partner readiness enters the inverse.

[Code](filters.py) · [Joint probabilities](filters.json) ·
[First-visit derivation](../collective_modes/README.md). Run from
the repository root

~~~sh
python -B -m model.candidate_laws.duet.openwave.second_visit.filters
~~~

## 1 · Which histories enter

Start a double or vacancy on the sharp ground ray at 0. Put the
opposite signs at 1, 4, 15 and 16. Give every hand except 0 the upper
ray $e_4$. Leave the remaining homes single and open all seams blank.
Give 0 and 6 price 3.5 and all others 3. Require the first jointly
ready comparison touching 0 or 6 to move the sign to 6 and leave
phase label 4 at the new single. Keep the earlier refusals. The
ordinary proposal rule runs throughout. Every entry below counts
a joint event per opening, with misses contributing zero.

For each column count $k$ preceding ready marks at 6 on which the
sign stays there. Use $k=0,16,32,48$ and reserve $k=9$ to test the
predictions. The spacing and the number of later holds were chosen
for numerical conditioning. Include every earlier wait, every
approved hold, and ready marks with a refusing peer.

* **First visit.** After those marks read the specified next
  questions on 6's journal. The terminal question must be an
  approved cancellation on 6–15. For setting 0 the first three
  rows count phase labels at 15 grouped as {0,3}, {1}, {2}.
  For setting 1 the fourth row counts {0,3}. Sum all work readings
  and the other phase tag.
* **Second visit.** Instead require mark $k+1$ at 6 to refund the
  sign to 0. Include all waits up to that mark. Select phase 4
  at the new single at 6 and sum work. Until the next price or
  load change require every specified question on 0–6 to be next
  on **both** journals. In the first two rows the change must be
  an approved reserve transfer 0→6 or a load move 0→6 respectively.
  For rows three and four require three approved holds at 0 on
  this edge first. All four rows count a wait by the sign on
  its next question after the change, at 0 for the reserve
  payment and 6 for the load move. Marginalize the new single's
  tags on the move.

On the second visit only 0 and 6 have reserves above the floor.
The shared-contact condition rules out a competing payment involving
either of them. Other approvals cannot fund a move or pay on a blank
seam. After the change the sign's next readiness depends only on
its own hand and price, so no comparison between disjoint event
orders is necessary.

At either visit insert one of four words **before** the terminal
sequence, including before its optional holds. The words in receipt
order are empty, ready, wait, and wait then ready. Each letter means a
setting-0 load question with the holder giving that answer and the
other participant waiting. Use edge 6–15 on the first visit and 0–6
on the second. These are selections on repeated free histories.
Neither answer gives an approved turn. The upper peer stays upper.

## The forward probabilities

The first-visit sum uses the [same channel](../collective_modes/triplet.py)
through the next ready mark. With ready and wait amplitudes $R_i,W_i$
its entry multiplier is $R_i\overline{R_j}/(1-W_iW_j)$. Track an
additional index $h$ counting holds. At each ready mark the weight of
a hold is $\eta=(13/165)d$, where $d$ is upper readiness at price 3.
The unchanged surviving weight is $1-6\eta$, giving total survival
$1-5\eta$. The launch turn $U$ acts on the sign, each hold applies
$U^\dagger$ to it and $U$ to the upper hand at 0, and the refund
reverses the hold. Thus the probability of tag 4 given an approved
refund is $|(U^{h-1})_{44}|^2$. Weight each contribution before
summing over $h$. Its correlation with the traveller matters.

For a specified insertion, the offer weight is $(13/1200)/T$
where $T$ is the probability of touching 6 or, on the second visit,
of touching either home. Multiply by the peer's wait probability
and apply the holder's answer filter. Use the same local matching
rule for terminal questions, with $1/600$ replacing $13/1200$ for
a directed reserve offer. On the second visit both changes leave the
sign at price 3. Only the load move turns its hand. The verifier
compares all rows and insertion words to the sequential comparator
on one positive branch per sign and visit. It checks the tag weight
on returns with zero through three holds.

## 2a · Reading one step independently of the journey

Ground and the excited direction reached by the launch span an
active plane. All earlier in-place turns and the refund preserve
it. The two populations and the real and imaginary parts of the
coherence give four real, unnormalized coordinates. For the first four columns
write the baseline, ready and wait tables as

$$
Z=LX,\qquad Y=c_R L\mathcal R X,\qquad N=c_W L\mathcal W X .
$$

The columns of $X$ include every earlier selection. $L$ contains
the common terminal effects. Each $c$ is positive and common to
the rows. Both $L$ and $X$ may differ across visits. Invertibility
of $Z$ lets us read the roots of $c_R\mathcal R$ and
$c_W\mathcal W$ from $A=YZ^{-1}$ and $B=NZ^{-1}$. Numerically we
divide the columns by baseline column norms and then the rows by
the resulting four-column baseline row norms, identically in all
panels. This only conjugates the answer matrices.

A diagonal answer filter with probabilities $a,b$ and relative
phase $\theta$ acts on populations by $a,b$ and on coherence by
$\sqrt{ab}\,e^{\pm i\theta}$. Its two middle roots by magnitude
therefore read the unsigned phase, modulo a turn and reflection.
For ready take $a=p_0,b=p_1$ with $p_0<p_1$. For wait take
$a=1-p_0,b=1-p_1$. The ready largest-to-smallest ratio $r$ and
wait smallest-to-largest ratio $w$ give

$$
p_0=\frac{1-w}{r-w},\qquad p_1=r p_0 .
$$

This requires the complementary two-score filters and consistent
readouts across words. The checker varies positive losses by
insertion and applies common row and column losses across panels.
It predicts the single-insertion readings at the unused $k=9$
and the two-insertion table from $ABZ$ at every column, to relative
error below $10^{-8}$. The two filters commute on these records.

## Controls and limits

* Advancing phase on the inserted wait by one ready step gives a
  wait angle of .0625 with the same admission probabilities.
  Scaling the inserted ready angle at 0 by the reserve ratio
  $7/6$ gives .0729167 there. Both changes are distinguishable
  in the joint probabilities. The controls change only the
  specified insertions.
* Erase the two cross terms at refund and the second baseline has
  rank two. The actual four columns give rank four. This excludes
  carrying only these two populations through that comparison.
* The normalized baseline condition numbers are 245 and 71 at 6,
  26909 and 5669 at 0 for double and vacancy respectively. The
  smallest calculated joint probability is about $8.9\times10^{-27}$.
  The tolerances describe numerical replay. A finite sample would
  require separate uncertainty and sensitivity analysis.

A single material memory transported with the sign still predicts
all these comparisons. This separates its phase per admission from
its changing admission rate and the number of waits. It leaves the
conversion to proper time, a rest-energy calibration and a spatial
wavelength open.
