# Which readings could set the rate of a modular hand?

**2a and 2b · Level-indexed repair v0.1.** P can recover the proportions $1:3:9$ of the [installed hand](README.md#what-turns-the-dial) in two ways. H can join the comparison. One further pairing fails even though each individual reading has the right odds. The records test which joint probabilities are compatible with the proposed flow. A physical test of the rotating probe is still needed.

## Three readings

Use the [repeated turns](../../README.md) on the [same two placements](../../../../../PLAN.md). This is a retrospective reading of a separate preparation from the [single burst](PLAN.md). Start the same seven stations with 321 units at P, H and D and one at each branch station. Take all four [fast grants](../../PLAN.md) at ordinary count 8 and both slow grants at 16. Use the eight openings once each at each of eight starts $t=25+12j$ for $j=0,\ldots,7$. At each start P has already paid $j$ extra triples. H has received one extra payment per triple. Match H’s payment number $q=t+j$ from P to P’s ordinary intake $t$ using their direct exchanges.

| Bit | What the observer keeps for a yes |
|---|---|
| A | P’s intake sizes at $t$ and $t+4$ differ. |
| B | F paid P at $t$. |
| C | At the matched receipt H’s register showed no increase in the latest mark from Y. |

P can close A only after the second intake. The comparison with C uses H’s Y registration. A zero denotes no and a one denotes yes. Count the 64 starts equally on each placement. Neither the starting positions of the branches nor a chosen spectral basis enter the [reader](joint.py).

| Ordered readings | Counts at P 662994 and H 662999 | Counts at P 1728332 and H 1728345 |
|---|---|---|
| A, B | 4, 12, 12, 36 | 4, 12, 12, 36 |
| A, C | 4, 12, 12, 36 | 4, 12, 12, 36 |
| B, C | 0, 16, 16, 32 | 8, 8, 8, 40 |
| S paid P at $t$, B | 10, 30, 6, 18 | 10, 30, 6, 18 |

The order is 00, 01, 10, 11. Each of A, B and C is positive 48 times. Shifting all starts forward by one, two or three ordinary turns gives the same tables. So do the [copies with equal final funding](../../balanced.json.gz). With the extra turns omitted the A,B table differs at every offset. The 64 labels share histories. These are exact proportions of the specified preparation. They carry no claim about independent draws or a universal frequency.

**Why the lag matters.** Each stable eight-turn strip pays P eight times from H, three from S and six from F. F repeats at lag four. The three S payments occupy distinct residues modulo four, so six of eight slow positions give a change. The [two cycles](../../wheel.py) explain this count. The [replay](joint.py) uses the [earlier decoder](../clock.py) to check that the openings and starts cover all 64 position pairs once. A depends on slow position, B and C on fast position. Indeed the joint counts factor as A times the pair B,C on both placements. A classical payment cycle accounts for all these observations.

## The overlap test

**Credit to Emad Mostaque.** We use his [construction from joint projections](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/HorizonFlow.lean#L321-L340) and the requirement that the resulting conjugations [agree on shared observables](https://github.com/emad-ii/physics/blob/09ff338d7bfd2938abb1b9ae36c34fb6c6633587/Derivations/HorizonFlow.lean#L440-L489). His implementation and uniqueness theorems use the hypotheses of his field model, including its probability law and transition identities. The finite tests and clock comparisons below are our derivations. We do not assume that model for the repair process.

Assume first that the four readings of a pair label rank-one joint spectral projections in a specified product basis, with positive reference weights $w_{ab}$ equal to the observed fractions. On a matrix unit from $j$ to $i$ the conjugation by $U(u)=\operatorname{diag}(w_i^{iu})$ multiplies by $\exp(iu\ln(w_i/w_j))$. To give one action on the first binary transition for **all real** $u$ regardless of the second outcome requires and suffices that

$$w_{10}/w_{00}=w_{11}/w_{01}.$$

The same cross product tests the second transition. When it holds, the weights factor, and both ratios are the corresponding marginal odds. This test uses the off-diagonal transitions. All the outcome projections themselves remain fixed.

With only the two marginal counts 16 and 48 for each reading, the joint counts must be $(a,16-a,16-a,32+a)$. Compatibility predicts $a(32+a)=(16-a)^2$, hence **four** double negatives and **36** double positives. A,B and A,C pass. The overlap on A gives the same action, even when the rest of the measured table is kept as one joint B,C outcome on its occupied support.

For each passing pair, put $z=e^{iu\ln3}$. Up to scalar phase the unitary is

$$\operatorname{diag}(1,z,z,z^2)=\operatorname{diag}(1,z)\otimes\operatorname{diag}(1,z).$$

Keeping either 01 or 10 together with 00 and 11 gives conditional weights $(1,3,9)/13$ on 52 starts. The two restrictions agree on the transition between 00 and 11. The full four-dimensional formula retains every start. It gives two equal middle weights. Recording a middle outcome without distinguishing the two possibilities would instead give $1:6:9$.

## What would fix one step?

Use the four-dimensional representation above or one of its three-weight restrictions. Suppose a pure probe and its next two equally spaced modular images are mutually orthogonal. On their three-dimensional span the step must carry the third image back to the first up to phase. To see this even in the full four-dimensional representation, decompose the probe into its components at the three distinct weights. Its entire orbit lies in their span, which can have dimension at most three. Orthogonality makes the three images a basis of that span. Unitarity then gives the return. The three eigenvalues of the step on this span are equally spaced around the circle. They are proportional to $1,z,z^2$, so $z$ is a primitive cube root of unity. The probe has weight $1/3$ in each of the three eigenspaces, by expanding the first image in the eigenbasis of a cyclic shift.

Thus the **least positive** step giving this motion is $2\pi/(3\ln3)$. The installed Fourier probe realizes it. Identifying one credit with this least step requires a physical comparison. Three sectors alone permit the reverse orientation and whole extra windings. The middle direction is also undetermined. The [Lean theorem](../../../../../../../../../../../../../../../../../../Lean/ObserverPatchHolography/PayRule/Clock.lean#L132-L199) proves the forward result for the specified probe and increment.

In particular, interpreting A and B themselves as spectral projections and their rolling readings as the motion of those same projections under this flow fails. Moving the start forward one changes each answer in 32 of 64 cases at either placement. Spectral projections are stationary at **every** parameter. Updating the record with a new exchange is a different operation. The same joint counts also arise by assigning each of the 64 starts equal spectral weight and grouping the results. That assignment gives trivial modular action. Testing a transition between sectors is essential.

## Does P already carry the required probe?

Before the first intake in each strip P knows its own credit number. Take that number modulo three, starting the dial at zero. Sort the later A,B readings by this earlier sector. The [replay](joint.py) also evaluates the [installed hand](../../../../../../../../../../../../../../../three_phase.py) on the same credit numbers. At the end of each eight-turn strip P has received 17 more payments. The hand advances two sectors, with the winding retained in the book.

| Sector at entry | P 662994, counts 00, 01, 10, 11 | P 1728332, same order |
|---|---|---|
| 0 | 1, 5, 4, 8 | 2, 6, 3, 13 |
| 1 | 2, 5, 7, 11 | 0, 2, 2, 14 |
| 2 | 1, 2, 1, 17 | 2, 4, 7, 9 |

Test the proposed identification directly. Suppose these later readings measure the spectral weights of that same sharp probe, with only its modular motion intervening. Every entry sector must give equal probabilities for 00, the combined middle space and 11. Taking the exact preparation frequencies as the proposed probabilities, all six comparisons disagree. Even fixed unequal efficiencies on 00 and 11 would require the same ratio between those two counts in every sector. At the second placement it runs from zero to $2/9$.

There is also a bound independent of the sector tags. If a fraction $r$ of the four-outcome reference comes from perfect three-position probes for this flow, each such probe contributes $1/3$ to 00. The recorded $4/64$ implies $r\le 3/16$. This bound for the unconditioned distribution is sharp. Mix three orthogonal Fourier positions equally on the 00, 01, 11 subspace, using a total weight $3/16$. The residual diagonal weights in units of $1/16$ are $0,2,3,8$. On a three-outcome restriction the corresponding bound is $3/13$, as in the [earlier clock test](../../../../../../../../../../../../../../../experiments/interval_clock/reference/BOUND.md). The argument here assumes the stated spectral identification and the exact equal-weight preparation.

This excludes using the **same readings** both as the reference distribution and as a measurement of the known sharp probe in every trial. It leaves fully consistent the supplied construction with different roles for the quiet reference and the prepared hand. A separate test would prepare one position, reserve the next two positions as predictions on that hand and read the adjacent phase responses against an independent reference.

## What if the two fast readings overlap?

B,C give the same individual odds as the passing pairs. At the first placement the 00 cell is absent. At the second, raising B has conditional odds one when C is zero and five when C is one. This excludes two separate binary factors with autonomous actions under the joint table. It leaves a weaker interpretation in which the two instruments share a degree of freedom.

* At the first placement even that interpretation fails for two complete qubits with jointly measurable sharp outcomes in a common faithful finite reference. Each low projection has half the total rank, since a qubit transition pairs its low and high subspaces. Commuting low projections therefore give equal ranks to 00 and 11. A faithful reference cannot assign zero weight to 00 and positive weight to 11.
* At the second placement take the direct sum of one shared qubit with weights $(2,6)$ and an independent pair with weights $(1,3,3,9)$, all divided by 24. B and C coincide on the first summand. On the second each acts on its own factor. The outcomes commute and the complete transition for either qubit triples the spectral weight. The counts in units of $1/24$ are $(3,3,3,15)$, the observed proportions. Tensoring with an independent A of odds three recovers the full table. B and C act on the same qubit in the first summand. Their full actions need not commute, though the recorded outcomes commute.

**An observable difference.** On the second placement suppose the complete B raising operator $E$ satisfies $\sigma E=3 E\sigma$, where $\sigma$ is the common faithful reference. This is the full continuous covariance premise. A calibrated flip $X=E+E^\dagger$ gives

$$X\sigma X^\dagger=(3P_{B0}+P_{B1}/3)\sigma.$$

Indeed the cross terms vanish because the two supports are orthogonal and commute with the reference. Hence the predicted positive fraction for C after the flip is $3p_{01}+p_{11}/3=7/12$. A flip commuting with the C outcome leaves $3/4$. An A flip with the same covariance gives $3/4$ as a control. A single sampled phase cannot establish the continuous premise. No such physical flip has been identified on these books. Paying an extra triple changes the drive and cannot be substituted for that independent calibration.

[Exact counts and controls](joint.py) · [Check the two possible middle outcomes, overlapping qubits and flip](test_modular.py) · [Replay instructions](README.md#replay)
