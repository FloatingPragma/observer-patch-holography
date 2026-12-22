# Can two halves leave their shared contact?

**Duet's two gate readings predict which four final contacts
clear a 12-home ring.** A comparison rule can send two halves
to opposite ends and then clear the same ring at the same total
cost. The two payments together miss the split. Their locations
and the thresholds for spending distinguish it.

There is also an intermediate case. In a class of real-valued
repairs a unit can split into two detectable halves, yet every
half remains paired across a single contact. The obstruction
uses the endpoint payments. It holds even if those two halves
are allowed to try to move.

[Executable and readings](pair_lock.py) · [Local Lean proof](PairLock.lean) ·
[Earlier split control](NULL.md) · [Real transfers with quadratic costs](../REAL_TRANSFER.md)

## 2a · Two probes, then a prediction for recombination

On [Duet L0](../../SPEC.md) prepare this ring. A zero in the
second line means a single. Use both $s=\pm1$.

~~~text
home    0   1   2   9  18  13  14  10  11  16   7   4
sign    s   0  −s   0   s   0  −s   0   s   0  −s   0
~~~

Put probes of sign $t=\pm1$ at 5 and 8 with their opposites at
3 and 15. Edges start blank. All hands are upper $e_4$. The
probes start at price 5 and all others at 19. Use matched,
approved contacts. Keep tag 4 on each new single. Every work
answer gives the same retained ray on these branches. This is
a controlled comparison. Local clocks count ready answers on
the participating lists. No ordering of unrelated events
supplies a duration.

1. Try both settings on 0–1, 2–9 and 18–13. Then compare
   1–2 and 18–9. Require all four interior homes to finish
   single. Two of the eight starting patterns allow this.
   All four subsequent setting pairs then clear the interior.
   Indeed if the first movements have indicators $a,b,c$,
   the two clearing conditions are $a=1-b=c$. They leave
   $as$ at 13 and $(1-a)s$ at 0.
2. Approach 5→1 and 8→18. Cross the two gates 1→2 and 18→9.
   On matched copies read the carrier's next ready probability
   immediately before and after each crossing. Use all answers
   on that next question. Return the probes by reversing the four
   moves. This restores the load, edge and reserve readings. On a
   separate continuation ask the two receivers a common question
   before any return, as described below.
3. Transfer one half each from 5 to 15 and 8 to 17. Repeat the
   approaches and gate tests. Keep refusals and reverse every
   successful move. Do the same twice more after further half
   transfers. The carrier reaches each gate with 4, 3½, then 3.
4. Predict the remaining charges on the two ends from the gates.
   Test the prediction by completing the other arc of the ring.

A separate 0→1 half transfer calibrates
$\beta=2\log(r_{1,\rm before}/r_{1,\rm after})$ at the recipient.
An upper probe carries its price through the gate and pays half
the edge cost. Thus a moving probe reads
$C=2\log(r_{\rm after}/r_{\rm before})/\beta$.
In the writing orientation of each gate the whole routes give
$C=1+2stx$ for gate share $x$. The first gate reports the
remaining share at 13 and the second reports the share at 0.

| Signs | Before | After on written gate | After on blank gate | Bills, in either order |
| --- | ---: | ---: | ---: | ---: |
| Like | .88903126 | .97640983 | .91725215 | 3, 1 |
| Opposite | .88903126 | .86167865 | .91725215 | −1, 1 |

For like signs a failed, fully approved test at price 4 identifies
the written gate directly. It takes 4½ to pay 3 at equal sharing
with a floor of 3. At 4 and 3½ **one** like gate passes,
and both opposite gates pass. At the floor neither like gate
passes. Of the opposite gates **only the written one** passes.
The replay checks all 32 matched
settings including the sign reversals. These counts describe
calculated branches, with no frequency weighting or sample claim.
For the clock inversion alone, absolute errors below $10^{-4}$
per probability suffice. All probabilities used exceed .34, so
each log ratio times two has error at most
$L=-4\log(1-10^{-4}/.34)$. The bill error is at most
$4L/(\beta-L)<.08$.

**Held comparison.** On 14–10, 11–16 and 7–4, pick hold,
move, hold if 13 retains the sign. Use move, hold, move if
0 retains it. Read the bills of 13–14, 10–11, 16–7 and 4–0,
using setting zero. The predictions are $(-1,0,-1,0)$ and
$(0,-1,0,-1)$ respectively. All 32 settings give the predicted
four bills and twelve singles. The reversed prediction fails to
clear the ring in every case. The ring has spent six load units
and stored six edge units. The probes have returned, with three
half payments each to the separate receivers.

## 2a · Hide both route labels and ask one common question

The opposite probes give a stronger result. Let the first gate
carry share $x$ with $0\le x\le1$. The other carries $1-x$.
These identities follow by summing signed changes on the two
sides of the cleared interior. No other contact has written to
these gates. Assume intact unit probes, equal sharing, the same
upper price response, and a common strictly increasing magnitude
cost $W$ on $[0,1]$ with $W(0)=0,W(1)=1$. Then

$$
C(x)=W(1-x)-W(x),\quad C(1-x)=-C(x),\quad
y(x)=r\exp[\beta C(x)/2].
$$

Here $r$ is the common incoming ready probability and $y$ the
next one. A single cost of $-1,+1$ or zero identifies $x=1,0$
or $1/2$, respectively. There is no assumption on the shape of
$W$ between the two calibrated endpoints. On the half-unit grid
an intact traversal needs an integral cost, so these are the only
possibilities **if the traversal is made**.

Now discard the individual payments and even the identity of the
written gate. After the two approved crossings, take a shared
2–9 load question at setting zero as the next question at both
homes. The two probe signs are equal. Include all four answers
before any selection on subsequent motion. Their ready filters
are independent at fixed incoming upper prices. Write
$y=y(x),z=y(1-x),a=y(1),b=y(0)$. The probability of two waits is

$$
P_{WW}=(1-y)(1-z),\qquad yz=ab=r^2.
$$

Since $a\le y\le b$,

$$
P_{WW}-(1-a)(1-b)=a+b-y-z=\frac{(b-y)(y-a)}{y}\ge0.
$$

The [finite proof](Pooled.lean) shows that equality for any weighted
pool of complete pairs requires $x=0$ or 1 on **every**
positive-weight case. Pooling the two gates from different trials
would lose the product identity. The native settings attain the
minimum because clearing the interior forces the complementary
whole patterns above. All 16 opposite-sign branches reproduce
that value numerically. This second argument also works without
the payment grid, on the stated response and selection domain.

**Resolution check.** On separate all-single copies give 2 and 9
upper hands and prices 4½ each. One approved half transfer from
2 to 9 supplies the other reference, prices 4 and 5. These give
the two-wait rates of the half split and the whole routes. The
program draws independent aggregate binomial counts at each
calculated conditional rate with 8,388,608 trials per arm.

| Arm | Calculated probability | Two waits |
| --- | ---: | ---: |
| Whole reference | .011445795 | 95,993 |
| Equal reference | .012314060 | 102,720 |
| Opposite probes pooled | .011445795 | 95,821 |

Take exact binomial intervals with error .01/3 each. Let $p_0$
and $p_h$ be the two reference rates and $p$ the pooled rate.
If weight $f$ lies exactly at the half split, the inequality
gives $p\ge p_0+f(p_h-p_0)$. Using the two lower reference limits
and upper pooled limit gives a simultaneous 99% upper bound
$f\le .24441$. The draws use the calculated probabilities.
They neither demonstrate exact saturation nor exclude arbitrarily
small fractional departures from a whole route. They give no
bound on histories in which either probe cannot pass.

## 1 · Let real midpoints compete with ordinary movements

The next calculations **change the admissible repairs**. They
test how much of the exclusion follows from the measured bills
and how much requires a choice of price away from whole readings.
They do not add fractional hands to Duet.

Allow deviations in $[-1,1]$ and real edge readings. Start with
whole values. A contact can hold, swap or try the exact arithmetic
mean at both ends. Allow either permutation of the two carried
prices. A local gain of load is the oriented change of edge
writing. Keep the half-unit grid and equal sharing. At each end

$$
2[H(q_{\rm new})-H(q_{\rm carried})]+W(z_{\rm new})-W(z_{\rm old})
\quad\hbox{must be an integer}.
$$

Use even load and edge prices, zero at zero and one at one. Write
$h=H(1/2)$ and $w=W(1/2)$, both strictly between zero and one.
Assume $W(n)$ and $W(n+1/2)-w$ are integral for integer $n$.
This holds, for example, if intact unit passages between those
offsets are always payable. It is an assumption outside the
measured whole domain. Equal load prices for the two signs
are a convention here, subject to the [allocation test](PARTITION.md).
Face corrections add integer writings
and leave loads unchanged. Reserve operations leave both unchanged.

### A sharp condition for separation

* If $2h+w$ is not integral there can be no first fractional
  event. A first midpoint between unlike whole parities would
  owe precisely this residue at each end.
* Suppose $2h+w$ is integral but $2w$ is not. Every half-valued
  home has **exactly one** half-written incident edge. Its other
  end is also half-valued. No two such edges share a home.
* The only remaining cases are $w=1/2$ and $h=1/4$ or $3/4$.
  Both admit separation with sufficient funds on the ring below.

Here is the induction for the second case. One whole and one
half input cannot produce a quarter by averaging. Their new
prices would be equal, so the two endpoint bills would differ
modulo one by $2h$, which is nonintegral. Hence all subsequent
loads and writings stay on the half grid, with no rounding.

Let $L$ be one for a half load and zero for a whole load, and
$E$ the corresponding edge flag. Use the incoming carried load
for the old $L$. A payable endpoint requires
$2h\,\Delta L+w\,\Delta E$ integral. As $2h+w$ is integral and
each change is in $\{-1,0,1\}$, this is equivalent to
$\Delta L=\Delta E$ by [lock](PairLock.lean). When the edge
becomes half-written, both old homes were whole and both new
ones are halves. Erasing that flag removes both halves. When
the flag does not change the actual transfer is integral, so
each physical home keeps its flag even with swapped prices.
An integer face correction also preserves all flags. This
proves the claim for every finite history. A cut missing all
paired contacts reads a whole total. A cut through a pair
can still resolve a half. The result concerns fractional support.
Two opposite halves belonging to different pairs can exchange
signs across a whole edge. No persistent identity is assigned to
one member of a pair.

For a **common** price $h=w$, an admitted split needs $3w$ integral.
Then $2w$ cannot be integral ([common](PairLock.lean)).
For example the smooth price $x^2+\sin^2(\pi x)/12$ passes every
integer-price test and allows a split at $w=1/3$. The first
three disjoint pairs can all split. The next attempt to cancel
halves from different pairs requires a debit of $-1/3$ of a
half unit at each end. The comparison fails. With the unmodified
quadratic price the very first split would require debits
$-5/4,3/4$ of a half unit and fails earlier.

A second sufficient condition for the half grid is available
if arbitrary real transfers are allowed. Require access to intact
unit probes stepping every resulting writing down in magnitude
until a residual $0<r<1$ can be tested across zero. For strictly
increasing $W$ on $[0,1]$, $W(1-r)-W(r)$ must be an integer
strictly between −1 and 1. Hence $r=1/2$
([residual](PairLock.lean)). The same steps imply the required
price residues on the tested writings. With whole openings,
continuity now gives the half grid for loads too. The flag proof
then applies without the midpoint restriction. Universal access
to those tests has not been established.

## 2a and 2b · A rival with separated halves

Set $H(1/2)=1/4$ or $3/4$. For the field use linear interpolation
of the integer squares, so $W(n+1/2)=n(n+1)+1/2$.
Keep prices at their homes during averaging. Apply the three
disjoint midpoints of step 1 and then the two interior midpoints.
The four interior homes clear and 0 and 13 each retain $s/2$,
five contacts apart. At each gate the like probe would pay
$W(3/2)-W(1/2)=2$ and the opposite one zero. This uses the specified
interpolation. A residue condition alone does not fix the 2.

At gate price 4 both like probes pass. At 3½ neither passes.
At the floor both opposite probes pass at zero cost.
Use the same two hold and intact-transfer settings at the gates.
The midpoint option is used to prepare and recombine the source.
These are alternative payment records, with no proposed quantum
instrument on a fractional hand.
An equal mixture of the two whole routes has exactly the same
mean bills but passes **one gate per trial** at both prices.
Finally take the three remaining disjoint midpoints and the
four final contacts from the held test, also as midpoints.
Every ring home returns to single. Twelve half writings store
the same six work units as the six whole writings. The local
credits and their timing can differ. The checker
uses exact fractions for this alternative. No intervening
face release is selected on either path.

**Scope for OW-01.** The calibrated Duet readings distinguish
these alternatives. The binding proof isolates a condition
under which halves can exist yet cannot separate. Neither
the choice of common fractional price nor the physical electric
identity of this signed work is established by a whole-price
test. The stronger exclusion even of a local half under
[quadratic real transfers](../REAL_TRANSFER.md) has a different
hypothesis. No new OpenWave grade follows from the comparison.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.pair_lock
cd Lean
lake env lean ../model/candidate_laws/duet/openwave/radar/PairLock.lean
lake env lean ../model/candidate_laws/duet/openwave/radar/Pooled.lean
~~~
