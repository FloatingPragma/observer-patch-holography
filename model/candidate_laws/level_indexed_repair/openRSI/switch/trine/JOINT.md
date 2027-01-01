# Four or five questions check a source with a known list of tickets

**2a and 2b · [four facing pairs][four] · Level 4 and two bounded Level 202 placements.** The three writers at D show their books. At A, B and C the readers can each see one first receipt. Given the list of possible tickets, they recover all joint weights of the original source and three extra orders. **Four fixed settings suffice for a specified sharp pole and five for T.** One common list of five works for every pole. Each count is minimal.

The [seven scalar contrasts][seven] assume that the extra orders are independent of the original ticket. Here each ticket can have its own distribution of orders. The [experiment allowing all 512 instructions][panels] removes the ticket restriction as well. The two experiments answer different calibration questions.

| Which tickets can the source use? | Specified sharp pole | Specified T pole |
|---|---|---|
| [Enrolled list][old] for that pole | 4 settings recover 160 weights | 5 recover 192 weights |
| [All 512 instructions][panels] | 7 settings matching the reference fix every weight, including the zeros | 22 matching settings fix all permitted predictions. Distinct sources can agree on all 108 settings. |

The first line permits arbitrary weights on a given support. The second asks what follows from matching the reference records without knowing the zeros. A setting in either line gives the full distribution of six bits on separate draws. The [spin comparison](#how-small-can-the-five-spreads-be) needs equality of opposite mixtures on all permitted records. An independently certified ticket list would reduce the measurements required to check it.

## What the readers compare

Use a fresh draw for each release. At D choose straight U and let the writers show the first two entries at their own stations. Record 0 for issue first and 1 for receipt first. At A, B and C choose U, straight V or turned V′. Keep each outlet's first receipt separately. Masks 3 and 5 give 0 and mask 7 gives 1. Use these five settings in A, B, C order.

| Setting | A | B | C |
|---|---|---|---|
| 1 | U | U | U |
| 2 | U | U | V |
| 3 | U | V | V′ |
| 4 | V′ | U | V′ |
| 5 | V′ | V | V |

For either sign of Z, L, R, M, N respectively **omit setting 1, 5, 1, 2, 1**. For either T sign keep all five. For every retained setting keep the joint frequencies of the six bits. Match by trial, with no shared elapsed time. These questions use the same [writers and outlets][four] as the quarter turn. Only D opens its private books.

**Source assumptions.** Retain the [list of possible old tickets][old] for each pole and the [wiring][wire]. Repeated draws on that pole have the same distribution independently of the choice of question. Allow the distribution of extra orders given an old ticket to differ between poles. No probabilities within the support need be known. Old tickets with identical instructions count as one alternative. The result is about the joint distribution on a draw. Correlations across successive draws and a source that changes with the question are outside the test.

## Reconstruct the frequencies

Use addition modulo two. An old ticket specifies three U bits $f$ and a split $v$. Its other two columns are $f+v$ and $f+R(v)$ with $R(v)=(v_0+v_1+v_2,v_2,v_0)$. The extra bits $r,p,q$ give D's three writer orders $(r,r+p,r+q)$, so D recovers the triple exactly. Remove $r$ from A's answer, $p$ from every straight V and $q$ from every turned V′. Each reader then has the indicated bit from an old column.

For each fixed triple form a vector $b$ of probabilities of that triple **and** each corrected three-bit answer, one block of eight per setting. There is no division by the triple's frequency. Make a matrix $M$ with one column per possible old ticket, putting a 1 at its answer in each block and zero elsewhere. For the unknown joint weights $w$ of those tickets with that triple,

$$ b=Mw,\qquad w=(M^\top M)^{-1}M^\top b. $$

The [rational replay](joint.py) checks the left inverse by multiplication on all twelve supports. The rank is 20 for each sharp pole and 24 for each T pole. The largest absolute row sum of the displayed inverse map is at most 4 on the indicated four-setting lists and $1737/340$ on the common five. If each input probability has absolute error at most $\epsilon$, multiply this error by the corresponding bound to control each inferred weight. If an independent check bounds the total probability of unlisted tickets by $\eta$, the same estimate with $\epsilon+\eta$ bounds the error on each listed joint weight before renormalization. Indeed each input receives at most $\eta$ from those extra tickets. These are systematic error bounds. Exact candidate tables must satisfy the original equations, nonnegativity and normalization.

Sum over the eight triples to obtain each old ticket's marginal. Equal independent orders require each joint weight to be one eighth of that marginal. With the supplied census the recovered weights pass this test and reproduce the old frequencies. These frequencies in turn determine every allowed transcript by the [one-open-group proof][access].

**Evidence.** The [archive][books] has 64 native releases per placement. The [reader][read] replays each signed payment and checks every local choice. The present test also reads D's writer orders from those books. Through the first receipts the groups exchange no payments, so the measured local tables compose for the other instructions. The joint frequencies here are exact counts for the supplied enrollment using those tables. Testing an independently produced source would require its six-bit frequencies.

## Why the list matters

Allow the 512 instructions of the [unrestricted experiment][panels]. For positive T start with its alternative source that gives every instruction positive weight. Use $d=(0,2,5,0,0,-4,-1,2)$ in split order 0 through 7, and $z$ the parity of $f$. On each instruction use weight

$$ \big(1+8\max(0,(-1)^z d_v)+(-1)^{z+v_1}\big)/4096, $$

where $v_1$ is the bit of weight two. The last term changes only the sign product for mask 2 among the eight logical questions. The replay verifies nonnegativity and equality to the original census on every six-bit probability of our five settings. Yet at D010, combining the U, V, U answers at A, B, C with the straight V writer order in D's books, the positive product fraction changes from $1/4$ to $5/16$. Thus the five reports alone cannot justify the ticket restriction.

## Why fewer settings fail

Positive T has six cells $(v,z)$, with $v$ written as an integer, low bit first.

$$ (1,0),\ (2,0),\ (5,1),\ (6,1),\ (7,0),\ (7,1). $$

Negative T flips the parity. At a sharp pole there are five cells, one for each split $1,2,5,6,7$. Each cell has four orientations $f$ of parity $z$. At any fixed D setting the corrected answer is $f$ plus a fixed word for that split. Across the orientations it visits each word of one parity once. The parity sign is

$$ \chi_s(v,z)=(-1)^{z+s\cdot v}, $$

where $s$ is the mask of straight V positions plus the transpose of $R$ applied to the mask of V′ positions. All eight masks occur, using U and straight V alone.

**Allow any of the 108 settings.** Give each cell uniform orientations and uniform extra orders. By the [six-bit record calculation][access], each setting, even one opening another group, gives one of two disjoint uniform distributions on 32 words according to a single sign $\chi_s$. The replay checks this on all 512 instructions. Thus a setting supplies just one linear constraint on changes of cell masses in this family.

For any four settings on T or three on a sharp pole choose a nonzero vector $h$ on the cells orthogonal to their sign rows and the constant row. There are fewer conditions than cells. Some other sign row detects $h$. Indeed, orthogonality to all eight rows would force $\sum_z(-1)^z h(v,z)$ to vanish at each split by orthogonality of the eight characters of three bits. Only the two T entries at 7 could remain, equal to one another. Their sum must also vanish. Perturb the positive cell masses by a small multiple of $h$. This preserves the chosen distributions and changes a missing one.

Even for the sharp poles alone one **common** list needs five settings. Four distinct masks must include one of $0,1,2,4,7$. At the corresponding sharp pole that sign is constant on all five cells. This leaves at most three informative settings. A repeated mask gives the same obstruction.

**Keep D open and preserve both marginals.** Starting from the supplied census add $h(v,z)/1024$ to each orientation with triple 000 and subtract it with triple 100. For each T sign the replay finds integer entries from $-2$ through 2 for every one of the 70 choices of four distinct masks, with $\chi_s\cdot h\ge4$ for some other mask. For each sharp pole it checks all 56 choices of three masks. Shorter lists can be extended. Every original atom has weight at least $1/512$. The changes preserve nonnegativity, the old ticket frequencies, the extra triple frequencies and every six-bit frequency at the tested D settings. Each corrected answer word sums the changes over its parity class, which gives zero there.

At the detecting setting ask for triple 000 and even corrected parity. Its probability changes by $4(\chi_s\cdot h)/2048\ge1/128$. For example, alter positive T alone. Balanced T then differs from balanced Z on this event by at least $1/256$. The five direct sign products stay fixed because their settings use an even number of straight V choices and the extra signs cancel in the product. This stronger control preserving both marginals uses a fixed open D. All minimum counts here concern settings chosen before the trial. Adaptive choices within a trial are a different design.

## How small can the five spreads be?

**[PC-015926, part (i)][pc] · a closed formula for a family of spin axes.** The original question asks for the least sum of standard deviations over all qubit preparations for specified sharp spin axes. Part (ii) asks which arrangements maximize this minimum. The ticket tests above concern the physical calibration needed to apply part (i) here. The geometric result below assumes a qubit and applies independently of any ticket model.

Use separate sharp measurements with outcomes $\pm1$ on copies of the same preparation. In the [positive matrix calibration][phase], identifying equal antipodal mixtures and including T forces three anticommuting directions. In coordinates $(Z,X,Y)$ the five axes are

$$ (1,0,0),\quad (-1/2,\pm\sqrt3/2,0),\quad (-1/2,0,\pm\sqrt3/2). $$

The replay checks the five sharp rows and T's signed means $(2,2,-4,5,-7)/8$ from the measured response tables. With weight $w\ge0$ on Z and unit weights on L, R, M, N, the exact minimum of the weighted sum of standard deviations is

$$ \min\left\{2\sqrt3,\ \frac{(w+1)\sqrt3+\sqrt{15}}2\right\}. $$

Z attains the first value and L the second. Both are enrolled preparations. Equal weights give $2\sqrt3$. Omitting Z changes the minimizer to a tilted pole. The switch occurs at $w=3-\sqrt5$.

**General rule.** Let unit spin axes lie in two perpendicular planes through Z. Within each plane pair the directions reflected about Z with equal nonnegative weights. A line on Z or perpendicular to Z in its plane can carry any weight. Signs of axes do not matter. For axes $a_j$ with weights $w_j$, the exact minimum is

$$ \min_{n\in\{Z,a_1,\ldots,a_N\}}\ \sum_j w_j |a_j\times n|. $$

To prove it, the spin spread for a Bloch vector $r$ is $\sqrt{1-(a_j\cdot r)^2}$. Extending $r$ to unit length cannot increase any spread. Fix $t=|r_Z|$ and write $u=r_X^2$, so $r_Y^2=1-t^2-u$. A pair in the first plane has dot products up to signs $ct\pm s\sqrt u$ with $c,s\ge0$ and $c^2+s^2=1$. Its summed spread is concave in $u$. Indeed $\sqrt{1-x^2}=1-\sum_{k\ge1} b_k x^{2k}$ with $b_k>0$. In the sum of the two powers only even powers of $\sqrt u$ survive, with nonnegative coefficients. Each truncated sum of spreads is concave and the limit holds also at $|x|=1$. The second plane uses $1-t^2-u$ in place of $u$. A minimum therefore occurs at an endpoint, in one of the two planes.

In that plane a pair contributes $2\max(st,c\sqrt{1-t^2})$ before weighting, by adding the absolute sines of the two angles. A pair in the other plane contributes $2\sqrt{1-c^2t^2}$. A single line fixed by reflection counts as a pair of half weight. Between successive switches $t=c$ in the chosen plane every term is concave in $t$. The minimum occurs at a switch or an endpoint. Before the first switch all terms are nonincreasing, so $t=0$ need only be kept when it is a switch. The switches are the listed lines and $t=1$ is Z. Evaluating them gives the formula.

[Qian's general approximation and extremal results][qian] and the [five-axis maximum][five] address the broader geometry question. The formula here applies to the specified reflection pairs. It leaves arbitrary lists and the maximizing arrangements at other sizes open. The source comparison tests a premise of the calibrated spin description. It supplies neither a general Born rule nor a clock law for free phase evolution.

Run `python3 -IBS joint.py` from this directory.

[four]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/README.md
[seven]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/CALIBRATION.md
[panels]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/PANELS.md
[old]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/device.py
[wire]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/device.py
[access]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/PROOF.md
[phase]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/PROOF.md
[books]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/books.json.gz
[read]: ../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/four/read.py
[pc]: https://openrsi.foundation/openrsi-physics/commons/p/PC-015926/
[qian]: https://github.com/OpenRSI-Foundation/physics-commons/issues/6598
[five]: https://github.com/OpenRSI-Foundation/physics-commons/issues/9101
