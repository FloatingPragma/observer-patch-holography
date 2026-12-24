# Can a remote listener distinguish a source from a change along the way?

[Plan and predictions](BEAM_PLAN.md) · [Local runs](beam.py) · [Readers](beam_reader.py) · [Fixed reference](beam_kernel.py) · [Hidden reversal](beam_blind.py) · [Shared comparison](beam_bit.py)

**In Hinge Return the separate lanes tell the listener which three of six sides were repaired. Adding the lanes loses that identification.** This remains true when the apparatus has one unknown extra reversal from the tested list. On [Hinge](../hinge/README.md) every one of the twenty settings gives the same probe contrast. Both are candidate laws. The final law remains open.

The distinction comes from a local return at a repaired home. The same two-dimensional screen predicts every measured lane. The test supplies a preparation and a classical reference distribution. It leaves proper time, a physical stress, a third spatial direction and a gravitational response open.

## 2a · A probe and its reference on the same sphere

Use Level 3, 1,280 homes, root 0. Take the [route and seeds](BEAM_PLAN.md) fixed before the respective releases. The first path goes from 196 to 650. Its threefold images go from 452 to 906 and from 516 to 842. Number the six disjoint pairs of successive interior homes from 0 to 5 in that order. The controller chooses three pairs and reverses the corresponding tree sides on all three paths before settlement. Call this choice the mask. The twenty possible masks have the same number of reversals and the same sum of squares at launch within a law.

To prepare the sphere, take the three rotated first signs from a settled pilot and multiply them in corresponding lanes. Opposite readings still have opposite signs. Each corner has positive product. Reversing the chosen tree sides is undone by the repair since the tree solution for the required change in votes is unique. The count at a home is $q=3+r$ for $r$ incident reversals. In this experiment $r$ is zero or one. The absolute first word at the neighbours is $q$ on Hinge and $6-q$ on Hinge Return. For Hinge divide incoming integers at local triple $t$ by $3^t$ throughout. This calibration assumes a known start of reception.

For the probe also change all three opening signs at 196 and at 906. Each affected corner sees two changes. The counts stay the same. In the original sign convention this operation negates the initial three entries at each emitter. Indeed flipping the frame at a home negates its words, including any stored word, and changes the signs on all incident edges. Reflection about the mean commutes with this simultaneous change. Both emitters have $q=3$, giving a difference of six per lane after alignment.

| Reading | Receiver | Subtract from | Path |
|---|---:|---:|---|
| Forward | 650 | 842 | From 196 |
| Reverse | 452 | 516 | From 906 |

Align lanes by the supplied rotation, subtract the receiver from its reference and divide by six. Each difference uses two delivered records on **one sphere**. Subtracting these two large signals exactly is a requirement on the reader. The other emitter cannot affect either record in that difference through arrival 18. Removing both launches gives zero in all lanes. For the second route use the same rotation on the addresses in the plan.

## 2a · Predict the first change from the paths

The prompt is the first nonzero contrast. Divide every lane by the signed prompt in the direct lane. Order the other lanes cyclically. The clock here just counts triples from the three neighbours. It has no assumed duration. The [first records](beam.json) and [control](../hinge/packet_clock/beam.json) give these exact readings on every mask.

| Law | First arrival | Absolute prompt before normalization | Sum at 14 after normalization |
|---|---:|---:|---:|
| Hinge | 13 | $(2/3)^{12}$ | 0 |
| Hinge Return | 13 | $(2/3)^{12}(3/4)^6=1/729$ | 3 |

Here is a separate calculation of what the receiver should hear. For an incoming vector $x_t$ put $S_t=\sum_k x_{t,k}$ and $p=2/(3+r)$. Before the sign on lane $k$ the output on Hinge Return is

$$
-x_{t,k}+pS_t+p^2 r\sum_{j<t}(pr-1)^{t-1-j}S_j .
$$

This follows by eliminating the initially empty returns in the [local rule](kernel.py). On Hinge take $r=0$ in the transfer regardless of the launch count. Use the signs read from the reference region at first delivery. Of all homes, only 72 can lie on a walk from 196 to 650 of length at most 18. [Propagation on those homes](beam.py) predicts all three lanes in both directions. The pilot and the separate measurements of the counts are used in this calculation. The blind reader below has no such measurements.

There is one shortest path. Each internal passage gives $2/3$ or $1/2$. The patch is bipartite, so one extra step must be a wait. Each of the six loaded passages gives a relative $1/2$ for a single wait. At 15, two distinct waits or a double wait give a constant $\binom{6}{2}/4-6/4=9/4$. On Hinge all waits vanish.

For the remaining contribution at 15, [enumerate the 71 walks](test_beam.py). Of these, 29 contain an immediate reversal. Each is the direct path with one out-and-back crossing inserted. After division by the direct coefficient, only the factors at the two ends of the inserted edge can change. The remaining 42 walks leave the direct path at index $i$ and return at $j$, one for each $0\le i<j\le13$ with $j-i=2k$. If $m$ loaded homes are skipped strictly between those indices, the relative coefficient is

$$
\frac49(-1)^{k-1}(4/3)^m .
$$

There are two extra passages, and each skipped loaded home removes a factor $3/4$. The strip encloses $k$ positive hexagons. Each of their $k-1$ shared edges is counted in opposite directions and contributes a minus sign. The reversed segment of the direct path has even length. Terms with $j=13$ arrive on a side lane, as do terms with $i=0$ in the reverse experiment. The test multiplies the individual signed factors independently of this strip formula.

## 2a · Which source changes does the probe see?

Pair the six indices in any of fifteen ways and choose one member per pair. Give the eight masks sign $\chi=+1$ for an even number of second choices and $-1$ for an odd number. Extend by zero to other masks. The change $\chi/8$ preserves normalization and all one-site and two-site distributions. Summing over a free choice cancels every function of at most two choices. This removes the waits and all immediate reversals at 15.

The [fifteen predictions](BEAM_PLAN.md) agree with the [delivered contrasts](beam.json). For instance 012435 raises the normalized sum by $49/6561$ per unit of that change and 021345 lowers it by the same amount. For 031425 the total change is zero, while the side lanes change by $49/13122$ forward and its negative in reverse. On [Hinge](../hinge/packet_clock/beam.json) every contrast vanishes. These are changes of ensemble averages. A particular release gives one of the underlying records.

There are five independent changes at fixed pair marginals. The fifteen pair indicators on the twenty masks have rank fifteen. The fifteen changes are orthogonal to them and have rank five by [exact elimination](beam_reader.py). The following ranks count how many of those five directions the mean readings distinguish.

| Last arrival | Sum of lanes | Separate forward lanes | Both directions | Forward lanes and mean forward power at 15 |
|---|---:|---:|---:|---:|
| 15 | 1 | 2 | 2 | 3 |
| 16 | 1 | 2 | 2 | 3 |
| 17 | 1 | 3 | 3 | 4 |
| 18 | 1 | 4 | 4 | 5 |

Power here means the sum of squares of the normalized contrasts at one arrival. The equality of the two totals also follows by reversing the paths. The endpoint factors agree, internal transfer is symmetric, and the odd number of crossed edges changes the sign of both signal and prompt. Reversing the six labels on the original symmetric patch therefore preserves the normalized total. No three-element mask is fixed by reversal. Three pair indicators are fixed. On the five-dimensional complement the trace of reversal is $0-3=-3$, leaving just one even direction. The nonzero total at 15 attains that bound. The symmetry argument applies before adding an extra reversal.

On **individual** releases the direct lane at 17 distinguishes all twenty masks. Its smallest separation after normalization is $5941/944784$. The lane sum there gives ten values and the power gives twenty. In the six-arrival aperture the forward power centroid relative to 13 ranges from about 3.69 to 4.07. The front stays fixed. Calling that shift a common clock delay would misidentify what changed.

On the reserved path from 713 to 460, each reader received only the two direct contrasts at 13 and 17 times an unknown common nonzero signed gain. Using their ratio and the first table, each identified all twenty settings. Reflecting the lane order for the changed turn predicted the other receiver's entire normalized profile in all forty decisions, including 18. The Hinge control gave forty twenty-way ties. The decoders assume a common gain across these two arrivals and calibrated subtraction. The gaps apply after these operations.

## 2a · Use the same reference for every change

For any positive reference $P$ on the measured masks let $K=-\ln P$. For a signed change $v$ of total zero the Shannon entropy in nats satisfies

$$
\left.\frac{dH(P+tv)}{dt}\right|_{t=0}
=-\sum_m v(m)(1+\ln P(m))=\sum_m v(m)K(m).
$$

On an eight-mask panel, three copies per positive mask and one per negative mask give a change of $\ln(3)/4$ in mean $K$ on going to uniform. The different responses at 15 show why this one number alone is insufficient. Hereafter **fix** $\chi$ to 031425 and take $P=(2+\chi)/40$ on all twenty masks. Write $U=1/20$. Every balanced $v$ is odd under complement because the fifteen spanning changes are odd. Hence the even terms of $K$ drop out, including the term in $\chi^2$, and

$$
v\cdot K=-\tfrac12\ln(3)\,v\cdot\chi,\qquad
(U-P)\cdot K=\ln(3)/10 .
$$

This last number is an entropy derivative at $P$ in direction $U-P$. For the finite step subtract the relative entropy $D(U\Vert P)=\ln(4/3)/5$ to obtain $H(U)-H(P)$. The multiplicities are supplied. These identities establish a finite classical comparison of measured counts. A physical energy density, its conservation and a regional gravity kernel require additional evidence.

### Can fixed power weights read that derivative?

On the first route [calibrate four weights](beam_kernel.py) on the differences between forward and reverse powers at 15 through 18. They recover $v\cdot\chi$ for every balanced change. Now add the same extra tree reversal in all three regions, away from the direct path. Each setting still matches the other settings in total launch strength. The first two readings stay fixed. Here are the [results on the new openings](beam_kernel.json).

| Extra side | Settings with unchanged profile | Failed calibrated contrasts out of 15 | Power rank | Rank with target |
|---|---:|---:|---:|---:|
| 192–256 | 20 | 0 | 5 | 5 |
| 197–199 | 0 | 15 | 5 | 5 |
| 212–215 | 0 | 15 | 5 | 5 |
| All three together | | | 8 | 9 |

The last row allows **eight** arbitrary weights on the two directions separately. The augmented rank rules out any one linear combination of these mean powers valid on all three apparatus settings. The target is the same in every row. The individual equal ranks explain why recalibrating on each apparatus would conceal the failure. The exclusion says nothing about a longer record, a nonlinear reader or different preparations.

## 2b · What survives one unknown extra reversal?

Keep the six pairs, the aperture and the threefold preparation. Allow any one of the 32 [eligible sides](BEAM_PLAN.md) off the route or the outside control. The reader knows this class, the correspondence of lanes and the prompt. It receives neither the chosen edge nor the prepared mask. There are $33\times20=660$ possibilities.

[Calculate a dictionary](beam_blind.py) on the regular chart, independently of any pilot. Use one fixed sign frame. Changing the frame multiplies every path between the same endpoints by the same sign, which cancels on normalization. Write $U_t$ for the common term in the output before subtracting the individual lane. Eliminating the history sum gives $U_t=p(S_t+S_{t-1})+(pr-1)U_{t-1}$ with zero past. Scaling inputs by $6^t$ and outputs by $6^{t+1}$ makes the calculation integral. Reflection and routing preserve squared norm, and dropping paths outside the region can only reduce it. Starting with three unit words therefore keeps even intermediate products below $100\cdot6^{18}<2^{63}$. These are calculated replies. Test them separately on the local protocol.

The first [33 releases](beam_blind.json) recovered the mask in all 66 directional comparisons. The [Hinge control](../hinge/packet_clock/beam_blind.json) predicted a constant contrast and recovered none. The complete [Hinge Return replay](beam_bit.json) tests all 660 possibilities with a new pilot. In each direction the following counts use readings from 13 up to the stated arrival.

| Reader | Different replies | Cases giving a unique mask | Cases fixing the opposite profile |
|---|---:|---:|---:|
| Sum through 15 | 72 | 0 | 0 |
| Lanes through 15 | 152 | 219 | 68 |
| Sum through 18 | 310 | 0 | 0 |
| Lanes through 17 or 18 | 653 | 660 | 646 |

The three normalized words at **17 alone** give the same 653 classes. One ratio alone cannot identify the mask on every preparation. Two can, for example the direct words at 15 and 17 divided by the prompt. This is a finite code for the measured source. The closest replies for different masks at 17 are $16/6561$ apart in maximum absolute difference. Across the complete six triples the minimum is $1/36$ and the minimum number of differing entries is two. Thus erasing one known normalized entry still permits identification. This guarantee assumes that the normalization survives. An unknown error in the prompt could disturb all ratios together.

**A difference between readers.** Under an independent uniform choice of extra side, each summed reply through 18 groups two reversed masks. There are 290 classes of size two and 20 of size four. In every class the sum of $\chi$ is zero. Consequently $P$ and $U$ induce exactly the same probability for every summed reply. Even an arbitrary function of those sums loses the change. The three lanes at 17 retain the mask. For any independent distribution on the 33 sides that stays fixed across the change, each lane triple has probability $P(m)$ times a conditional factor common to both experiments. The ratio of the two triple probabilities on their support equals $P(m)/U(m)$. The derivative for the **mask** can thus be read by decoding it. The entropy of the complete detector includes the conditional uncertainty within each mask.

### One comparison fixes the opposite prediction

Seven pairs still give identical records in one direction through 18 and different records in the other direction at 18. For example, with mask 024 and side 202–205 or 226–238, the forward reader cannot decide. The reverse direct word at 18 differs by $-32/243$ between the two normalized records. At least one bit from elsewhere is required in the worst case for this reader and these inputs.

[One bit suffices](beam_bit.py). For each tied pair, order the two opposite triples at 17 lexicographically. The seven larger triples form a list disjoint from the smaller ones. Ask the opposite reader whether its triple is on that fixed list. The local triple and this answer select one prediction for both profiles. In both directions all 660 predictions agree with the withheld readings, including arrival 18. The smallest separation between distinct triples at 17 is $1/729$. An error strictly below half that in every normalized entry permits nearest-triple decoding before sending the bit. All the replays here use exact words.

The bit counts **additional** information once each end has its contrast, its prompt, the dictionary and the common ordering. The comparison uses stored records after delivery. No claim is made about when the answer could travel between homes. This is classical recovery in the prepared experiment. It gives no protection for a moving particle and supplies no independent duration or curvature.

## Replay

From the repository root run

~~~sh
python -B -m model.candidate_laws.hinge_return.beam
python -B -m model.candidate_laws.hinge_return.beam_kernel
python -B -m model.candidate_laws.hinge_return.beam_blind
python -B -m model.candidate_laws.hinge_return.beam_bit
~~~

Add `--hinge` to the first and third commands for the separate control. The scripts use the [ordered local protocol](../hinge/local_protocol.py), [return rule](kernel.py) and [independent array check](replay.py) on every opening. The local executions use the Python laws in this repository. They are separate from Collider archives. Each SHA-256 covers the compact JSON array of rational strings in arrival, home and lane order after the stated Hinge normalization. The exhaustive file records one SHA-256 per side over the sorted compact JSON object of pilot, blank and twenty release digests. The [tests](test_beam_blind.py) rerun the 33 cases per law and check the complete dictionary. Use the fourth command to regenerate every batch of the exhaustive file.
