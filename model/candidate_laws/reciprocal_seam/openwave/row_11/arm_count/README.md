# The three sharp readings of two balanced arms

**A conditional count for OW-11.** On every balanced symmetric integer tree in the
class below the receivers can distinguish exactly three independent pure
weak directions of sharp electric work. The prices are
$A, A+d_L/2, A+d_R/2$. Two coincide when the fork lengths agree.
The proof includes every accidental tie and starts from all 126 orders,
before choosing a label detector.

On one Level 202 layout the three lines are also unique minima **while
holding the two measured bits fixed**. A fourth label
admits a minimum of the mean, with spread. Releasing the label constraint
allows both high lines to go down. The apparatus, charge references and
choice to require sharp work remain essential. [Design and prior
knowledge](DESIGN.md) · [Observer criterion](../DESIGN.md) ·
[Exact readings](readings.json)

## Which experiment did the archive support?

The receiver at 1569394661 compares reports from the two ends of each
enrolled seam in [this aperture](fixture.json). The 25 owners belong to
Level 202, radius 7904, release `20261203-electric-seams-v1`, manifest
SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
Only two of the 44 incident enrolled contacts have strict writes in the
archive, at service ranks 11 and 19. **Neither supplies a required fork
birth.** Thirteen of the 25 opening loads differ from this experiment.
Ranks give order only.

[Fresh copies](records.py) use the archived enrollment and visit order
with supplied openings. There are four weak leaves on each side and a
shared weak root. Each side has two forks, each serving two leaves.
Twelve fixed positive thirds compensate inside the 22-owner cut, three
outside. Route flux along the tree with outward reading equal to minus
the total charge below that edge, and zero on the other links. Park the
face step. The native [electric rule](../../../electric.py) then updates
the flux on each repaired or exchanged link. For four neutral uppers and
five negative lowers the inside cut reads $-3$ thirds throughout the
comparison of complete preparations.

Open a double at each fork, a vacancy at its first leaf and the displaced
colour at its second. With the root lower, the 44 visits give four strict
writes at ranks 1, 3, 17 and 17. Exchange each fork with its second leaf.
The 256 histories group into 16 collar records. Each gives all 16
alternating orders with the same relative signs and equal absolute
amplitude. The [receipt](readings.json) keeps the opening, both service
lists and the agreement test. None of these new histories is attributed
to the archived opening.

## What the receiver can test

Use matched copies. For work record both signed readings, check
reciprocity and add $E^2/36$ once per link, with $E$ in thirds and
$\kappa=18$ as in [c4](../../../SPEC.md). Sharp means zero variance in
this total. Resolving the individual readings can reveal the weak order.
Measure comparison signs on separate copies. Exchange two endpoints by
swapping along their unique tree path and reversing all but its last
swap. This restores every relay. All 36 transpositions on all 126 orders
return the expected signed fluxes, giving 4,536 complete columns.
The coherent meter compares a whole permutation with idle and requires
no record of which alternative occurred. This control and the common
phase reference are supplied by the apparatus.

Index a word by its four upper sites. In the [weak
test](../PROOF.md#what-the-pulses-can-change), $L$ maps the word to the
sum of its four triples. A charged pure weak doublet passes $Lu=0$.
There is a direct sign reading for this test. If $S_{ij}$ exchanges two
sites, then

$$
L^*L=\sum_{i<j} S_{ij}-12I.
$$

Each word has 16 exchanges that fix it. Every distinct word one exchange
away shares a unique triple. The incidence product has diagonal four, so
the formula follows. For a normalized preparation the mean odd
probability over the 36 idle comparisons is therefore
$1/3-\|Lu\|^2/72$. The three signals reach $1/3$. Resolving the order
first gives $5/18$. These are exact model probabilities. Finite samples
would require bounds on the deficit and work spread.

## Why the count is forced in this class

One stem of length $\ell$ joins the root to the distributor of each arm.
Two paths of equal length $d$ lead from that distributor to its forks.
Both lengths are positive integers. Each fork has two unit links to the
leaves. Let $x,z$ count the lowers at the two forks and $y=x+z$.
The outward readings are three times the lower count below the link
minus a fixed integer offset. Use the same terminal offset $t$ at all
four leaves, the same list $b$ along both fork paths and a list $c$
along the stem. Every other reading is constant across the 126 words.
The two arms can differ. For the experiment the offsets in outward order
are

| Arm | $d$ | $\ell$ | $t$ | $b$ | $c$ |
|---|---:|---:|---:|---|---|
| L | 1 | 2 | 1 | 3 | 7, 7 |
| R | 3 | 2 | 0 | 3, 2, 1 | 8, 7 |

Subtract the sum of squares at $x=z=1$. Direct expansion gives

$$
18d n +9\ell(y-2)(y-3)
+\big[9(1+d+5\ell)-6(t+\sum b+\sum c)\big](y-2),
\qquad n=\binom{x}{2}+\binom{z}{2}.
$$

**Balance** means the bracket vanishes on each arm. This is a hypothesis
on the reference. The excited comparison below has $n=1$ and samples
both $y=2,3$, so it requires precisely this cancellation. Integrality
forces $d+\ell$ odd. Put $m=(y-2)(y-3)/2$. With baseline $A$, twice
the work gap is the dot product

$$
(n_L,n_R,m_L,m_R)\cdot(d_L,d_R,\ell_L,\ell_R).
$$

Number each arm's leaves 0 through 3 and its shared root 4. Globally
the right leaves take numbers 5 through 8. Write upper pairs as digits
and use the two unnormalized responses

$$
a=02-03-12+13,\qquad b=01-23-04-14+24+34 .
$$

Here $b$ denotes a response, distinct from the offset list. Join each
chosen pair with that on the other arm. The launch $T_{00}=aa$ and
$T_{10}=ba$, $T_{01}=ab$ have squared norms 16, 24, 24 and disjoint
supports. All three pass $L$. The respective cost coefficients are zero
and the first two unit vectors. This establishes existence. The following
ceiling checks every other possible response, including arbitrary
superpositions.

1. The 126 words give ten different coefficient vectors. A set of equal
   cost can contain no two distinct vectors ordered componentwise, by
   positivity. For a difference $v$ with $v_1=v_3$ and $v_2=v_4$ modulo
   two, its dot product is $v_1+v_2$ modulo two. Odd excludes a tie.
2. [The finite calculation](count.py) checks all 1,023 nonempty subsets
   under just these necessary tests. There are 13 maximal compatible
   sets. Every true equal-cost set lies inside one of them.
3. For each maximal set take all its columns of $L$. Reduction modulo
   101 certifies a lower bound on rank over the complex numbers through
   a nonzero minor. Rational elimination agrees. The nullity in each
   case equals the number of the three disjoint signals whose
   coefficient vector belongs to the set. [All 13 ranks](readings.json)
   are recorded. Restricting to any subset can only remove signals
   because their supports are disjoint. This proves the ceiling.

As a positive challenge, allow weights $(1,3,1,2)$ in the dot product,
violating the left parity condition. At twice-gap four the 36 columns
have a new kernel vector given in the receipt. This is an arithmetic
control outside integer balance. A physical change of the prepared
reference also matters. Exchange the positive at 1569394682 with the
neutral at 1569394669 through the root, restoring the root. The same cut
still reads $-3$ thirds and only the lowest line remains sharp and pure.

## Are these minima?

At each arm compare the two commuting permutations
$W=(01)(23)$ and $R=(02)(13)$ with idle. Set the bit to one on the
joint sign $W=+1,R=-1$, with projector $G=(I+W)(I-R)/4$.
The bits were chosen after inspecting the known signals. Each comparison
commutes with total work and preserves the weak space. To launch a high
line from $aa$, transpose 12 and 34 on one side. The even test on $W$
refuses $3/8$ of all trials. The odd test on $R$ refuses a further $1/4$
of all trials. The surviving $3/8$ give that side's $b$ exactly.
The untouched side retains $a$.

For $G=1$ a contributing word must have $x\ne z$. Indeed when counts
agree, $R$ either fixes the word or acts as $W$. Thus $y=1,2,3$.
For $y=2,3$ one full fork costs $d_i/2$. For $y=1$ the stem costs
$\ell_i/2$ and the other arm has at least three lowers, costing at
least $d_j/2$. Whenever $d_i\le\ell_i+d_j$ for each side, the bit
therefore enforces a work gap of at least $d_i/2$ even before the weak
test. The nonnegative costs give the baseline bound at 00. The three
signals attain these bounds. Any preparation attaining one must be
sharp there, so the count and the measured bits give uniqueness in each
of these three pure weak sectors.

The measured example satisfies both inequalities. The projector onto
the 42 weak directions is checked by idempotence, symmetry, rank and
annihilation by $L$. Its intersection with each joint sign gives the
dimensions below. For 11 the two eigenvalues of the compressed work are
$(121\pm6\sqrt{2})/36$. Neither is sharp under work itself.

| Bits | Weak dimension | Minimum mean work | Sharp weak line |
|---|---:|---:|---|
| 00 | 26 | $49/36$ | $aa$ |
| 10 | 7 | $67/36$ | $ba$ |
| 01 | 7 | $103/36$ | $ab$ |
| 11 | 2 | $(121-6\sqrt{2})/36$ | none |

Changing the comparison changes the conclusion.

* Holding only individual pair parities allows an even-even singlet
  proportional to $(I+S_{01})S_{12}aa$ on the tested side. Its mean
  is $A+d_i/3$ and its interchange sign is positive.
* Releasing the bits, $S_{12}$ on a high line preserves weak purity,
  removes its one bit and lowers work by $d_i/6$. A partial exchange
  $\exp(it S_{12})$ lowers it by $(d_i/6)\sin^2 t$ because the initial
  line is sharp. Reversing both launch transpositions lowers it by
  $d_i/4$ and returns the lowest line with probability $3/8$ under
  the four odd pair tests. These are booked operations. The
  [general result](../PROOF.md) treats the unrestricted minimum.

The gap fraction here is $1/3$ against $206/3476$ for OW-11, invariant
under any common positive scale and zero shift. Nothing in this test
selects the reference, proves conservation of the two bits under released
dynamics, or equates the measured electric work to a charged lepton's
rest mass. A universal family count and the required masses remain open.

## Reproduce

From the research root with Python, NumPy, NetworkX, SymPy and the
repository dependencies, run

~~~sh
module=model.candidate_laws.reciprocal_seam.openwave.row_11.arm_count
python3 -B -m "$module.count" --verify
~~~

The frozen aperture suffices. To recheck it on the mounted release, run

~~~sh
run='/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations/level202-r7904'
dir=model/candidate_laws/reciprocal_seam/openwave/row_11/arm_count
python3 -B -m "$module.survey" "$run" | cmp - "$dir/fixture.json"
~~~
