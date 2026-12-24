# Can separate homes compare their readings?

[Plan and follow-up](CONTACT_PLAN.md) · [Two lanes](contact.py) · [One lane](single.py) · [Original comparisons](contacts.json) · [Follow-up comparisons](single.json) · [Tests](test_contact.py)

**2a and 2b · Hinge Votes.** Take home 192 and its neighbour 96. Each reads a local clock without using their mutual contact. When 192 reconstructs what it sent, 96 can find the same packet among shuffled receipts. The first two matches relate their readings. The next twelve in that direction obey the same relation. The test in the other direction gives thirteen further matches. For each of fourteen sends the reply comes back two positions later on the first clock.

This measures a relation between local reports. Each home replies once per complete group by construction. A response two positions later is a consequence of that rule. Its physical duration, distance and dependence on an independent source remain open.

## How to compare without timestamps

Use the [prepared disks](PHASES.md), the same root and the same interior windows. Each contact under test has two other lanes at each end. Exclude the tested contact at both ends, even during calibration. Read the sum at the centre and the differences at its neighbour. Calibrate at the first two local groups. Shuffle later probes and apply the gain and rounding tests below. A separate reader has the ordered local receipts to reconstruct messages.

At a home the absolute values in any first column give the launch triple $q$ because the three-colouring transports all slots. After the launch the two retained entries at corner $i$ are $-q_{i+1},q_{i-1}$. These and the nine received words suffice to apply the [reflection](README.md), retain the next two entries and predict the three outgoing words on the tested contact. Reverse the slot order across the side and apply the sign opposite to that received first. This calculation takes no simulator register.

Pair each prediction with its local reading and each received triple with its own local reading. Shuffle the two lists separately. Match only by the three words, requiring unique content in each list. Boundary sends and receipts can have no counterpart in the other window. Repeat with exact triples rounded to 16 fractional bits. The matches agree. Reducing the identifier to the sign of one word loses uniqueness. The experiment assumes an accurate local history, a known contact with its slot correspondence and identical quantizers. It supplies no robustness claim for messages with independent noise at the two ends.

Sort the matches by the sender's phase reading. The first two pairs are $(1,2),(2,3)$ in either direction. They determine the affine map $t\mapsto t+1$ for transmissions. Test every later pair by [cross multiplication](../../../Lean/Time/ClockComparison.lean#L168). Swapping the two last recipient readings where at least two later pairs exist breaks both comparisons. Compose the forward match with the reverse send at that receiving group to obtain a return. Sending and receiving are different events. The match identifies a message, without asserting simultaneity.

## Why the first calibration lost six comparisons

The [first readers](PHASES.md) need both signs. With two lanes left, one can infer the missing sign if both signs are present. Write $a$ for the sum of all three signs, $b$ for a remaining sign. The second sum divided by seven and the second difference projection along the marked corner both have coefficient $1-2ab/5$. Infer $a$ separately from each reader and fill the repeated lane by copying its equal partner. This works only if both sign classes remain.

On the first five preparations and a further Level 4 opening, this leaves 12 of 18 comparisons. They give 144 later matches and 90 returns. On each preparation the remaining contact leaves equal signs at both ends. The missing entries in [the original reports](contacts.json) retain these failures.

## One remaining lane is enough

Let $x$ contain the three incoming words in one lane. Write $l=\sum x_i/7$. As in the phase experiment the first difference column is $bu$, where $u$ is a rotation of $(2,-1,-1)$. Put $A=u\cdot x/2$, $B=Ku\cdot x/6$ and $X=A-aB$. The projections remove a common addition to all three words. The following identity gives the squared gain when the same positive factor $g$ multiplies the three entries.

$$
g^2=X^2+\frac85 bXB+4B^2.
$$

To see this at unit gain, use the [incoming vectors](PHASES.md) for the high mode. At even positions $(X,B)=(C_{t-1},-b S_t/2)/c$ and at odd positions $(X,B)=(b C_t,S_{t-1}/2)/c$. In either case substitution gives one by $\sin\theta_2=2/5$. The expression is a positive definite quadratic form. Its square root is a norm. This gain estimate uses no position, parity or measured frequency of the sum.

The first two groups suffice to set up both tables in the supplied steady family. In the sum channel $b=l_1$, $a=b\,\mathrm{sign}(1-l_2)$ and $r=(1-l_2)/(2ab)$. In the difference channel recover $b$ from the first difference column, then $s=-b B_2$ and $a=(1-A_2)/(bs)$. Both estimates of $a,b$ must agree. For a quantity with sine $f$, the even and odd subsequences obey $z_{t+4}=(2-4f^2)z_{t+2}-z_t$. The initial coefficients follow from the same incoming vectors.

| Quantity | $f$ | 0 | 1 | 2 | 3 |
| --- | --- | --- | --- | --- | --- |
| $l$ | $r$ | 1 | $b$ | $l_2$ | $b(1-4r^2)+2ar$ |
| $A$ | $s$ | 1 | $b$ | $A_2$ | $b(1-4s^2)+as$ |
| $B$ | $s$ | 0 | 0 | $B_2$ | $s$ |

The zero column initializes the recurrence. The candidates offered to the reader start at one. Use the sum alone for position with known gain. With hidden gain the sum reader also uses the difference **amplitude** on that lane. The other home uses the difference projections for position. These instruments still share a preparation and a response law.

## What rounding and false reports allow

Round each raw word after applying its lane gain $1\le g\le2$. Half a bin is $\epsilon=2^{-17}$. The errors of $l,A,B$ are bounded by $3\epsilon/7,2\epsilon,\epsilon$ respectively. By the triangle inequality the gain error is at most $|\delta X|+2|\delta B|\le5\epsilon$. For a prediction $y$ with error coefficient $e$ retain it if the measured coordinate differs from $\hat g y$ by at most $\epsilon(e+5|y|)$. Use both coordinates for differences. Compare by signed rational squaring.

Two predictions $y,z$ are disjoint in a coordinate whenever

$$
(1-5\epsilon)|y-z|>\epsilon(2e+5|y|+5|z|).
$$

The [tests](test_contact.py) check every pair through position 16, both signs of $a$ and $b$ and each rotation. They check the raw error box at every vertex. The guarantee requires accurate calibration, a common gain across the three entries of each lane and a steady interior. The comparison of rounded tags has its own assumptions above.

In a separate fault test use all three incoming lanes for the clock. Each lane alone supplies a position, so any two honest lanes give the correct position. At each later position replace one lane by its previous report at gain $7/5$. The other two recover the correct reading. Replace two lanes and the majority gives the previous position instead. This is correction of the local reading after delivery. It does not repair a damaged transmission or a fault already propagated by the law.

## Results and limitations

| Test | Contact comparisons resolved | Later matches, both directions | Returns |
| --- | ---: | ---: | ---: |
| Two spare lanes | 12 of 18 | 144 | 90 |
| One spare lane, same comparisons | 18 of 18 | 216 | 135 |
| One spare lane, new Level 4 preparation | 3 of 3 | 75 | 42 |

The follow-up tries all four choices of one spare lane per end and counts each comparison once. The initial runs use the [listed chart settings](phases.json). The additional openings use centre 192 and radius 16. Seed 14130410 uses turn zero and colour two. Seed 14130411 uses turn one and colour one. [The follow-up](single.json) records the digests. With an unknown gain and the difference amplitude withheld, the sum alone gives multiple positions for 521 of 708 sampled probes. These count repeated gain tests on the same histories. They do not estimate a general probability of failure.

Adding a constant $\delta$ to one clock changes the inferred one-way delays to $1+\delta$ and $1-\delta$ in a common unit. Every $|\delta|<1$ keeps them positive and leaves the return unchanged. A common change of physical rate also escapes this comparison. The readings give neither a unique synchronization nor a measured speed or curvature.

## A remaining ambiguity even with equal travel times in both directions

The [time and signals requirement](../../candidate_laws/REQUIREMENTS.md) asks how long propagation takes after removing local delay. The [clock and echo argument](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1878-L1892) needs that distinction. The matched transmissions leave an exact freedom.

Consider descriptions with a common rate, a constant processing interval $d_i$ at each home, and a reciprocal travel interval $p_{ij}=p_{ji}>0$ on each contact. A local reading $t$ marks receipt of the group that generates the reply. The receiver has no separate reading of when the reply leaves. Allow an offset $\beta_i$ for comparing the readings. The observed one-position transfer in each direction requires

$
d_i+p_{ij}=1+\beta_j-\beta_i,\qquad
d_j+p_{ij}=1+\beta_i-\beta_j .
$

Adding and subtracting gives all solutions on a connected set of these contacts, up to a common origin $K$.

$
p_{ij}=1-\frac{d_i+d_j}{2},\qquad \beta_i=K-\frac{d_i}{2}.
$

Every assignment $0\le d_i<1$ works simultaneously. The same formulas hold beyond this range whenever all travel intervals stay positive and the assumed apparatus permits the processing intervals. Packet values and order remain fixed because the update reads the corresponding groups and has no separate duration input. Every closed sequence cancels the offsets. Thus even complete return measurements on this pattern cannot separate processing from travel.

The [comparison](contact.py) checks two assignments against every forward and reverse match. With both processing intervals $1/4$, travel takes $3/4$ each way. With $1/2$ at the centre and $1/4$ at its neighbours, travel takes $5/8$ each way. Both give exactly two between receipts. These are possible descriptions, with no global clock added to the repair.

This identifies the missing reading in this class. An independent measurement of the **sum** of processing intervals at the ends of a contact suffices. Subtract the sum from the return interval and halve the remainder. A bound of width $w$ on the sum leaves width $w/2$ in reciprocal travel time before other errors. Reading the same receipt phases more finely cannot supply that measurement.

## Replay

Run from the repository root with the model dependencies installed.

~~~sh
python -m model.candidate_laws.hinge_votes.contact
python -m model.candidate_laws.hinge_votes.single
python -m pytest -q model/archived_laws/hinge_votes/test_contact.py
~~~
