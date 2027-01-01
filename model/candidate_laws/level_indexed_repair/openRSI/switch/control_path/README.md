# Two switches change the sections at fixed work volume

**2a and 2b · Level-indexed repair v0.1.** Comparing their books on A’s entrance clock, U, B and W find **18 joint exits in 330 entrances** with four sweeps of the switches. With nine sweeps they find **54 in 990**. Both reproduce the reference frequency $3/55$. The two section areas move in opposite directions. An [intermediate shape](CALIBRATION.md) keeps B's section fixed and raises both measured B entropies. D's report stays out of the decisions. Its three path comparisons break the reference reciprocity in opposite directions in the two experiments.

[Predictions](PLAN.md) · [Replay](control.py) · [Reference tours](../../../experiments/tidal_shape/reply_area/four/README.md) · [Path comparison](../RECIPROCITY.md)

## The experiment

Keep the three placements on Level 2 and bounded Level 202, both attachments of D and both input priorities. This gives twelve openings. D touches W, and A and C take the roles U and W in either order. Use the same seed, 1477, initial doors, working contacts and collectors as the reference. A's selected exit goes to P. The other selected exits use the first numbered collector at each reader. U has a spare.

**Change the drive.** Begin with one resident per worker. Replace the original 5,400 extra units at T by external grants. Give P one unit at a time, clearing after each grant. A counts its receipts from P. Start at entrance 82. At each entrance take the last issue of each reader before that trip. Match the books retrospectively at the same entrance. Count every entrance during the experiment, including exact repeats.

**One operation.** After the trip clears, the laboratory may give one unit to the owner of each of the five collector outlets and clear again. This makes the four readers repeat their last doors at the next entrance. It costs five extra units. The preceding issues stay in their books.

**Two flags.** Write $X=1$ if U's previous issue used the spare and $Z=1$ if W's previous issue went to D. Each reads its own outgoing door. The laboratory supplies access to both reports, the switches, funding and clearance checks. No local communication time is inferred.

A sweep visits 55 successive readings of the ordinary drive. At each reading take one entrance by default. Each applicable doubling multiplies this number by two. To take four entrances, apply the operation after the first three and let the fourth advance normally.

* **Four sweeps.** Use each on/off combination once. U's switch doubles when $X=0$. W's doubles when $Z=1$. Both switches have half duty. There is no separate volume adjustment.
* **Nine sweeps.** W always doubles when $Z=0$. On the first four sweeps U doubles when $X=1$. This fraction is calibrated to the triple frequency.
* **148 sweeps.** Use the four-sweep flags with the first switch active 8 times in 37 and the second once in 4. Use every combination. This tests a shape between the reference and its reflection.
* **Control.** Disable U's switch in the nine sweeps. The triple count remains 54 but there are only 846 entrances. The volume changes.

## Can P make the decisions?

Yes, with a chart for the placement. In a separate check, train on the original 55 readings at entrances 82–136. For each payment to A, P records whether A paid back before P next paid A. Associate the preceding cyclic history of these bits with the two flags. Use 22 bits when D touches A and 54 when D touches C.

On the controlled releases P starts with its first 81 payment histories. At the issue starting a group, the lookup uses only earlier bits. P knows how many repeats it ordered. For its next lookup it appends just the response to the last payment of the group, the ordinary advance. The comparison of sections keeps every entrance. P recovers both flags at all **112,200** group starts across the four settings and twelve openings. This check needs the registered chart and the command history. Transport of the actual grant orders remains external.

## Why the operation works

Include the one payment from P. Together the six incoming units supply one for each exit from the path, in counts $(2,1,1,2)$ in path order. A full turn at each reader exactly spends those units plus one from each neighbour. No site can issue a fourth time first, since it has received at most three units above its resident.

If a turn were unfinished after clearance, each reader's missing issues would equal the number of missing inward payments from neighbours. Summing shows every missing issue must be internal. It must also point to a reader missing an issue. Every unfinished turn lacks its third issue, the old last door. Following those doors in the unfinished set would yield a cycle. The [admissible last doors][four] have none. Thus each reader makes exactly three issues. The argument allows the grants to arrive after the entry trip clears.

P receives one payment from A over such a turn. Between successive payments to A, P must use a collector. A single externally funded trip can therefore enter A at most once. The replay checks that the supplementary grants never create another entrance and that every sweep restores the reference sequence.

## What D can check

Use $u,b,w$ for the selected exits and $\Delta=P(u,b,w)$. The [work calibration][ends] uses $a=P(b,w)/\Delta$ and $c=P(u,b)/\Delta$. The squared section areas at U and W are $\Delta a/64$ and $\Delta c/64$. Follow last doors to an exit. From D count paths ending at $u,b,w$. In reverse count paths to each numbered D exit separately.

| Drive | Entrances | Triples | $b,w$ | $u,b$ | D pays W | From D | To either specified D exit |
|---|---:|---:|---:|---:|---:|---:|---:|
| Reference | 55 | 3 | 9 | 8 | 13 | 1, 3, 8 | 1, 3, 8 |
| Four sweeps | 330 | 18 | 48 | 54 | 68 | 6, 16, 42 | 9, 24, 63 |
| 148 sweeps | 9,900 | 540 | 1,524 | 1,530 | 2,180 | 180, 508, 1,344 | 225, 635, 1,680 |
| Nine sweeps | 990 | 54 | 186 | 126 | 274 | 18, 62, 168 | 9, 31, 84 |

The four sweeps exchange the two section values. The nine sweeps give $(a,c)=(31/9,7/3)$ and change even the unordered pair. Every opening gives the displayed counts. The two D exits agree separately. The common factor $K$ taking forward to reverse counts changes from one to $3/2$, $5/4$ or $1/2$.

## What fixes the response

One binary flag alone cannot give a different common multiplicity to its two classes while preserving $\Delta$. Either the multipliers agree or the flagged subset must itself have triple fraction $3/55$. Coprimality rules that out for a proper nonempty subset of 55.

Let the nine-sweep type of switch have rational duty fractions $r$ at U and $s$ at W. Cycle through the Cartesian product of the two switch schedules. A reading then has relative multiplicity
$$
 (1+rX)(1+s(1-Z)).
$$
This preserves equal weights on all completions of each exterior pattern and factors over the two flags. By the [completion counts][ends],
$$
 a=3+r,\qquad c=2+\frac{2}{3(1+s)},\qquad
 \Delta^{-1}=3ac-a-c.
$$
Fixing the volume gives $16s=21r+15rs$. At $s=1$ it requires $r=4/9$. Negative $r,s$ near zero are accessible up to a common multiplier by reversing both flags and using duties $-r/(1+r),-s/(1+s)$. The four sweeps give $r=s=-1/3$. Thus rational settings approach the reference from either side.

The controller leaves the three D options equally represented within each $X$ class at $Z=0$. The [reciprocity equations](../RECIPROCITY.md#which-frequencies-force-the-derivative) with $t_0=t_1=1/3$ therefore predict, for $p=P(\text{D pays W})$,
$$
 55p=5a-2,\qquad K=\frac{1}{1+s},\qquad
 55p'=5,\quad K'=-21/16 .
$$
Primes are limits per unit of measured $a$ at the reference along the fixed-volume settings. These slopes follow from the counting law. The table tests three finite displacements. The laboratory chooses the gate schedule. The shape and path readings follow on this drive. These records leave an autonomous choice of weights, a proper area and a gravitational response open.

## Replay

Run `python3 -IBS control.py` to check the archived reference and reconstruct all four controlled experiments on each opening. Run `python3 -IB control.py --native` with NumPy and a C compiler to rerun all funding schedules through [reserved grants](../../../continuation.py). It checks both service traversals, every funding cut and the complete books of all seven workers against the independent replay. The controlled runs are generated in memory. Repeated tours are dependent.

[four]: ../../../experiments/tidal_shape/reply_area/four/README.md
[ends]: ../../../experiments/tidal_shape/reply_area/endpoints/README.md
