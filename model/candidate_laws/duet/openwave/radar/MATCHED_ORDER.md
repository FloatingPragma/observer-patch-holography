# Transport at matched exposure

**Two paths with the same prices, moves and numbers of approved contacts
give different phase readings and different probabilities of a later full
payment.** For a particular final setting the shorter reference sequence
makes a detector miss impossible. Reversing two holds makes a miss possible.
The upper hand remembers the order of approvals. Inserting any number of
failed attempts leaves this polarization unchanged.

[Calculation](matched_order.py) · [Direct clock sample](ORDER_CLOCK.md)
· [Payment calibration](TIMED_PAIR.md) · [Duet rule](../../SPEC.md)

## 2a · One opening, two orders

On blank L0, put sign $s$ at 0 and $-s$ at 2, with 1, 3, 4 and all
remaining homes single. Start all hands at $e_4$. Give 0, 1, 3 and 4
reserve 3.5 and the others 3. An A is an approved 0–1 hold retaining
the sign at 0, a B the corresponding 0–4 hold. Read words left to right.

1. Compare AB with BA. On a longer pair compare grouped $A^{13}B^{13}$
   with interchanged $A^7B^6A^6B^7$. Each participant counts every
   ready reply, including those where the partner waits.
2. Register a shared face-0 question. Either outcome leaves the face
   stable. Transfer half a unit of reserve from 1 to 2. Move the signs
   0→4 and 2→3 and let them meet at 3–4.
3. Read at 3 the phase tag of the sign from 0. Separately hide both
   terminal tags and the setting. At 1 register whether the first
   subsequent face-0 question pays anyone and count ready answers
   on that face through payment. All offers after the meeting are free.

For controlled copies supply the addresses with retries until approval,
apart from the single marker. For a separate free comparison recognize
the local lists in the ordinary lottery as specified below.

| Sign at 0 | Order | Miss at 3 on undo | Tag 4 at 3, fair setting | First pays | Mean ready at 1 |
|---|---|---:|---:|---:|---:|
| + | AB or grouped | 0 | .875000 | .824341 | 1.186273 |
| + | BA | .013911 | .877076 | .824464 | 1.186062 |
| + | Interchanged | .612335 | .359390 | .792940 | 1.237355 |
| − | AB or grouped | 0 | .875000 | .824350 | 1.186288 |
| − | BA | .011665 | .875441 | .824373 | 1.186239 |
| − | Interchanged | .286551 | .522282 | .802902 | 1.221288 |

The first numeric column fixes the strict sense at 4 to $-s$.
The last three average over one fair shared setting. The two payment
columns condition on both displaced singles giving tag 4 during the
moves. Below we remove that condition. All numbers in this table
are calculated probabilities or means.

## 1 · Why the order survives

Use A and B also for the upper matrices at 0. The axes are those of
ports 1 and 5. On the AB path the sign carries $BAe_4$ before moving.
Movement applies $B^{-1}$ and the final undo applies $A^{-1}$.
The detector therefore receives $e_4$ up to a scalar. On BA the
product is $A^{-1}B^{-1}AB$. Every intervening ready or wait filter
is scalar on the upper doublet, as are the transport link and the
joint strict sign here. Thus the zero holds for every retry record.

A port pulse has eigenvalues 1 and $\exp(-is\pi/6)$, so twelve identical
turns give the identity. Grouping thirteen of each restores AB. The
interchange crosses two blocks of six. The checker uses independent
160-bit pulse matrices and compares with a sum over all approved native
work and phase branches at the meeting. It averages the
[sector response tables](TIMED_PAIR.md) only after forming the joint
probabilities for each shared setting.

Three controls remove the signal. Inserting a full B cycle between the
two A blocks gives $A^7B^{12}A^6B$ and the grouped result. Moving twelve
B holds instead to 2–3 after the transfer also restores the reading
on the controlled schedule. That control changes the individual clocks
and free address exposure. Mixing $e_3$ and $e_4$ equally at 0 removes
all order dependence for these two detector tags by rotation invariance.

## 2b · Could the prefix select different inputs?

For the free comparison require the next question on **each still
needed list** to be the next specified contact there. Protect all five
lists until the common marker. It separates the holds from the rest.
Use a single attempt per required contact, retaining either marker result.
After it, allow all three orders of the two moves and transfer consistent
with the transfer preceding 2→3. Each participant leaves the required set
after its last listed event. Average over all its subsequent disjoint
reports. In the controlled experiment keep every retry.

The probability for a particular free word of length $k$ at 0,
including both displaced 4s but neither terminal answer, is

$$
(13q^2/450)^k\frac{25}{450}
\frac{3\cdot 2\cdot13^2\cdot26}{450\cdot420\cdot335\cdot250}
p^3 q^5 h ,
$$

where $q=\exp((\gamma-3.5)/16)$, $p=\exp((\gamma-3)/16)$ and
$h=.981485166166\ldots$. The denominators count slots touching
unfinished lists. The final powers come from one transfer at prices
3.5 and 3, two moves at 3.5 on both sides, and a meeting at 3. The
single at 4 has received one inverse B modulo twelve. The move undoes
it. The other displaced single accounts for $h$. Work outcomes have
the same probabilities for all upper orientations.

This is $4.29614\,10^{-11}$ for either short word and
$3.47952\,10^{-49}$ for either long word. They are very rare free
patterns. The ratio is one for **every** upper input at 0. For matched
retries each additional hold attempt contributes the same addressed
weight and two scalar reply probabilities at the same prices. Move
the retry lists with their contacts. Partner totals then agree as well.
No part of the comparison selects on a later payment. The common marker
and the meeting order the lists without assigning time to unrelated
offers.

### Hiding every tag

For the two controlled long words let the strict setting be fair.
After the moves home 2 is in the triplet sector with weight
$\epsilon=(1-h)/2$. In the other sector every passive comparison
agrees with the table above. No selection on home 2 is needed.
With two spare halves until the payment, the first face-0 question
has approval probability in $[1/e,1]$ even on the exceptional branch.
Using the lower end on grouped and the upper end on interchanged,
and allowing $10^{-8}$ for calculation error, gives

* grouped first payment above .8200 for either sign,
* interchanged below .8048 for either sign.

On 16,000 independent controlled copies call interchanged at 3,002
or more unpaid first questions. The two binomial error bounds are
.006407 and .007394 rounded up. A separate
[price-corrected clock](AFTER_PAIR.md) at 3, stopped at 6,144 ready
marks, has T call probability below .063 or above .238 respectively.
At least 14 calls in 96 copies gives both errors below .01.
The script checks these tails by interval recurrence. These are
predictions. The [26 direct releases](ORDER_CLOCK.md) use the undo
setting and a sequential clock, a different comparison.

A dependence on port order at equal exposure separates this transport
from a clock driven solely by ready totals. It establishes no rotation
in observer space, proper time along the path or transverse wave.
The timing of an ordinary reserve payment already carries the contrast.

~~~sh
python -B -m model.candidate_laws.duet.openwave.radar.matched_order
~~~
