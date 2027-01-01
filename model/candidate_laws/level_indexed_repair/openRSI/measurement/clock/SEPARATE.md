# Can two more observers distinguish the balanced preparations?

**2a and 2b · Level-indexed repair v0.1.** Yes. At direct Z two observers each compare their own first two receipts. By comparing their answers they can identify which balanced preparation was used on **80 of 128** equally weighted trials. Even a reader given all the writer instructions can do no better on this menu. Combining their result with the [earlier disclosure](DISCLOSURE.md) predicts the N answer on **every matched release**.

The records already exist in the [three-pair experiment](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/README.md). Pooling reports across stations on one trial is a supplied comparison. A link delivering those reports to a single receiver remains open.

## Which receipts count?

Use the [four poles](REFIT.md#the-four-preparations) Z and M of either sign. For turned gates, use the L input for M. Hold the placement and order fixed. Balance the two signs within each axis, using 32 tickets per sign. Use the same instruction on separate releases to score predictions across settings.

| Placement | Junction J | First pair U, V | Second pair U, V | Third V |
|---|---:|---:|---:|---:|
| Complete Level 4 | 1028 | 1566, 1563 | 22, 21 | 77 |
| Bounded Level 202, widths 5 and 6 | 32674306 | 32674422, 32674421 | 33363970, 33360901 | 32676905 |

Read 3 and 5 as plus and 7 as minus. At setting 0 (Z), each V receives its own first sign followed by its partner U's first sign. Write $d_i=1$ if these signs differ at pair $i$ and zero otherwise. On setting 7 (N), each U receives the same two signs in reverse order. Even before a detector is selected, comparing the first receipts of both partners gives the same $d_i$. The [preparation and release](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/acquire.py) fix the order of those operations. The readings use local receipt counts throughout.

Ask whether exactly one of the first two pairs reports a difference. Write $h=d_1\mathbin{\mathrm{XOR}}d_2$. This bit needs no gate label, writer instruction, J record or third pair.

| Balanced preparation | $h=0$ | $h=1$ |
|---|---:|---:|
| Z | 32 | 32 |
| M | 16 | 48 |

Guess Z on zero and M on one. The total variation distance is $1/4$ and equal-prior success is $(32+48)/128=5/8$. The [replay](separate.py) checks each of the three placements and both orders separately. Either of those first two V reports alone gives distance $1/8$. At **each** of the eight fixed settings the best single station's entire archived payment word also gives just $1/8$. The junction's Z record with third V's first sign and, separately, J's N product still give zero.

## Forecast the other answer

In direct Z let J's three incoming signs be $a,b,u$ in receipt order, and third V's first sign be $v$. The earlier report is $F=(a,b,z,m)$ with $z=abu$, $m=abv$. Changing from setting 4 (M) to 7 (N) changes the selected member in pairs one and two only. Each split changes one sign. Therefore
$$
 n=m(-1)^h .
$$
The [archived junction products](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/books.json.gz) agree on all 384 matched instructions, including the unenrolled controls. N was read on its own release. This prediction uses no erasure of a prior reading.

**A second way to check the parity.** Beside $F$ even one supplementary receipt suffices if the unused relay is admitted. In straight order use the first receipt at 1559 or 32674383, in turned order at 125 or 33360927. Call its sign $r$. Take $p$ from J's Z receipts on the first branch in straight order or the second branch in turned order. In branch order the first two signs are $b,a$ on Level 4 and $a,b$ on the collars.

The [two loaded programs](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py) put the parity of all three active splits in the alternate first branch in straight order and the alternate second branch in turned order. Indeed the turn sends $(i,j,k)$ to $(i\oplus j\oplus k,k,i)$, whose parity is $j$. Thus $pr=(-1)^{d_1+d_2+d_3}$ and $n=zpr$. The relay alone gives distance zero. This check uses an alternative instruction written in advance. The two V reports above use only the active pairs' received signs.

## Why no other one-trial comparison can beat 5/8

Keep only the six possible values of $(z,m,h)$. Let $c=d_3$ be one when $z\ne m$ and zero otherwise. On a pole of sign $s$, Z fixes $z=s$ and M fixes $m=s$. The resulting counts determine all six probabilities.

| Pole | $(c,h)=(0,1)$ | $(1,1)$ | $(1,0)$ |
|---|---:|---:|---:|
| Z of either sign | 8 | 8 | 16 |
| M of either sign | 8 | 16 | 8 |

Here is one conditional rule for **all four poles**. Given $(z,m,h)$ draw the first signs of U in pairs one and two independently and fairly. Set U's third sign so their product is $z$. If $h=0$ the first two splits are both one. Otherwise use $(1,0)$ and $(0,1)$ equally. Set the third split to $c$. For turned gates invert the turn to recover the written splits. The [enrollment](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py) gives exactly these conditional frequencies. The replay reconstructs every instruction multiplicity on every pole and checks each instruction returns the given triple.

The instruction fixes the archived response at any setting. Thus the six probabilities give an exact classical description of this menu and its mixtures. To model several records together draw the conditional instruction once and keep it for all of them. The rule also gives a positive matrix fit by putting the probabilities on the diagonal and using the corresponding conditional response probabilities as diagonal effects. Equivalent mixtures on the extended menu have identical diagonals because the triple itself can be reported.

For the two balanced pools the distance of the six probabilities is $1/4$. Processing by any common conditional rule cannot increase total variation, by the triangle inequality. Even the complete instruction distributions therefore have distance at most $1/4$, and $h$ attains it. The bound covers joint reports and decisions based on the records of one instruction. It excludes access to the enrollment name, ticket index, or additional independent draws from the same pool.

The [equal-mean bound](REFIT.md) remains valid for its two original questions. If the extra comparison is available, equal densities for these pools would incorrectly predict equal frequencies of $h=0$. Every exact positive matrix fit **including this comparison** must separate the means by at least $1/4$ in trace distance. Indeed the difference of their densities has trace zero, so its positive and negative parts each have trace equal to half its trace norm. An effect between zero and identity can give a probability difference of at most this size. The diagonal model attains it. The four-pole result supplies neither a preparation mechanism for the weights nor a general physical law for who can exchange reports.

Run `python3 -IBS separate.py` here. The counts are exact for the archived censuses. Repeated tickets and placements give no independent sampling precision.
