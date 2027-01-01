# Does W hear D's last return when the laboratory repeats a trip?

**2a and 2b · [Switch settings](../switch/control_path/README.md) · [Exact replay](switch_marks.py)**

On the ordinary drive W hears D's last return in [two local receipts](MARKS.md). With grants to D that test gives **47,165 false positives** and no missed returns across 144,792 entrances. A different count recovers D's entire relative door at every cut.

* When D touches C, W is C. W's own book suffices.
* When D touches A, W is A. With the command history withheld, even A's whole book and P's whole book together can leave the answer open. **One bit from B** suffices. Ask whether B's total number of entries is odd.

These are comparisons at cleared cuts before A's next receipt from P. They require matching the records at that entrance. No delivery time for B's answer is assumed.

## Why the bit works

A repeat combines one P entrance with five supplementary grants, one per collector outlet. At clearance each of the four readers has completed one turn. Ordinary advances have no supplementary grants. Before entrance 82 only ordinary advances occur. This gives W a calibration without D's initial door.

Count from the opening. Let $J$ count W's payments to D, $J_0$ the count at W's first receipt from D, and $R$ the number of receipts from D. Write $H$ for completed repeats. D receives only from W and gets two direct grants per repeat. It retains its original stock at each cleared cut. Since its first return, D has therefore issued $J-J_0+2H$ more times. Exactly $R-1$ of those issues completed another turn. Its last door relative to the door to W is

$$
 d=J-J_0-3(R-1)+2H\in\{0,1,2\}.
$$

Zero means return. The old test can fail when a direct grant advances D to an exit without another receipt at W. It cannot miss a true return. After D's final issue to W, W can issue at most twice without paying D again. A payment to D would force a later D issue. Every receipt from that return onward needs an issue before clearance.

Each of B and C has one collector outlet when D touches C. B also has one when D touches A. For a one-outlet reader, issues minus receipts equals $H$ at clearance. Its book length has that same parity. With $\epsilon$ the bit from C's own length or B's length as appropriate, W computes

$$
 d=(J-J_0-3(R-1)+2\epsilon)\bmod 4.
$$

The remainder equals the door because the true value is between zero and two. This uses neither D's book nor the schedule. The reader's own local counts and one parity bit are sufficient for any such sequence of repeats after calibration.

## Why A may need help

On bounded Level 202 take A, B, C, D at 76, 107, 138, 51. Compare the nine and 148 sweeps just before **entrance 86**. In both cases the preceding operation was a repeat. A's complete 232-entry prefix agrees byte for byte, as does P's entire record before paying A. Both inlet priorities give the same obstruction. The shared counts are $J_0=1$, $J=39$ and $R=15$.

| Drive | Total repeats | B's entries | D's relative last door |
|---|---:|---:|---|
| Nine sweeps | 3 | 93 | 2, second exit |
| 148 sweeps | 2 | 92 | 0, return |

The work volume is the same on these two experiments. Without the drive label or command log no rule on those local prefixes can always decide. The laboratory could also supply the parity of its completed repeats. This is a requirement of one bit at this comparison. No claim is made about the minimum cost of carrying it over an entire run.

For the registered report $M=[d=0]$, the [conditional entropy test](CONDITIONAL.md) can use the recovered value. The [switch count](../switch/control_path/README.md#what-fixes-the-response) gives $55P(M)=5a-2$, hence slope 5 at fixed volume. A common gain would require about 1.00787. This closes the return measurement for the stated drive and shared reports. Charging for the entire local book or conditioning on B's parity itself gives a different entropy. The physical information charge and proper area remain open.

## What changed in P's history?

At each send, let $b$ say A paid P back since the previous send, $e$ say A's last issue went to P, and $h$ say the preceding entrance was repeated. On every comparison,

$$
 b=e\lor h.
$$

On an ordinary trip a return to P ends the trip, so it is A's last issue. A repeated trip gives P one payment during A's complete turn even when A finishes on another door. Thus a single reply paired with A's last issue distinguishes the new drive from merely reweighting the ordinary records. Every entry in the table is a count over one placement. The two numbers in each pair are replies and issues last pointing to P.

| Drive | Entrances | D returns | W at A | W at C |
|---|---:|---:|---:|---:|
| Four sweeps | 330 | 68 | 206, 126 | 194, 144 |
| 148 sweeps | 9,900 | 2,180 | 5,312, 4,032 | 4,868, 4,050 |
| Nine sweeps | 990 | 274 | 711, 504 | 684, 324 |
| Volume control | 846 | 234 | 567, 432 | 540, 324 |

The [balance test](BUYER.md) holds on the changed records. Sum its sliding difference over every entrance. The actual totals are 0 in 34 runs and 1 in 14, exactly the first score minus the last. In the nine sweeps at C site 138, attaching each old history to its repeated door tuple instead gives −54 when W is A and −56 when W is C. The actual totals are 0 and 1 respectively. The obstruction concerns the old pairing. The controller's separate memory drops duplicate responses when choosing the next group. This comparison keeps them all.

### Different slopes on the two sides

Each ordinary sweep of 55 advances gives $q=24$ replies when W is A and $q=21$ when W is C. Repeats add only ones. With $S$ sweeps and $N$ entrances the reply frequency $Q$ therefore satisfies $NQ=N-(55-q)S$. Reading the preceding interval rather than the following one has the same count because the first incoming bit equals the final ordinary reply.

For the [rational duty schedules](../switch/control_path/README.md#what-fixes-the-response) let $r=a-3$ and $s=21r/(16-15r)$. At fixed volume, entrances per sweep equal 55 times the mean multiplicity of a triple, since all triples have $X=Z=0$. This multiplicity is $1+s$ for $r\ge0$ and $1/(1+r)$ when the flags reverse. Thus

$$
 55Q=q+(55-q)
 \begin{cases}
 -r,&r\le 0,\\
 21r/(16+6r),&r\ge0 .
 \end{cases}
$$

P sees an increase on **both** sides. This frequency has no two-sided derivative in $a$ at the reference, though the central door frequencies do. The limits use successively longer finite schedules. The three fixed-volume displacements test the formula directly.

Run `python3 -IBS switch_marks.py` here. It checks the reference digest and uses the switch team's [Python trial](../switch/control_path/control.py) for four settings, three placements, two attachments and both priorities. W's prediction precedes comparison with D's last issue and the grant log. These are dependent records from the supplied laboratory controller. There is no new native acquisition.
