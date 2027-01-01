# One more sign lets H distinguish the two feedback rules

**2a and 2b · [Four branches at P and H][apparatus].** After one turn on X+, H looks at the sign on D and the sign on C six exchanges later. With H's feedback the signs disagree **eight times in eight**. With both local controllers they agree **eight times in eight**. Each sign separately reads one four times. The joint counts of all four branches in the first window agree between these two operations.

The same extra bit identifies **all eight openings** before any turn. Without it, two mixtures of openings agree on every allowed report. The size of a quantum description then depends on whether it must give those mixtures the same matrix.

## The record and the question

P and H are slots 0 and 33 on Level 2, 0 and 3 on the bounded Level 202 patch. Use both door orientations and the eight equally funded [openings][calibration]. Each buyer numbers its triples of issues by the payment to its partner. H receives P's payment $j$ before making its own triple $j$. Each buyer counts the branch replies after its own triple and before the next. In four exchanges one reply gives sign zero and two give one. P reads A and B. H reads C and D.

Choose one operation throughout a run. The **fixed pulse** funds a prescribed split on C and D. With **H's feedback**, H chooses a pulse or a hold from earlier C and D comparisons. These operations use blocks of 64 exchanges. With **both controllers**, P and H use their own receipts and delivered dates to choose the funding of all four branches. The [controllers][local] probe after exchange 64 and use changes through partner payment 88 before the correction at exchange 96. The [grant cut][reader] follows H's triple for the specified exchange and P's receipt of H's payment. The experiment supplies the grants and their timing.

Request zero through four turns. In the resulting block use the eight starts $j=16,21,26,31,36,41,46,51$ relative to the block's start. Report $(A,C,B,D)$ at one start, giving each start weight $1/8$. In the extended test append $V$, H's sign on C starting at $j+6$. The two windows of that report are disjoint. The last scored group is 60. It includes P's payment 61 at H and closes before H's triple 61, before the next intervention. Different reports can share entries. These are counts in the same release. The start, other readings and intermediate turns are hidden.

For each operation ask how small a description can give the exact counts for each opening. A classical model mixes labels. A quantum model prepares a positive trace-one matrix and uses a positive measurement whose effects sum to identity. Mixing preparations mixes their representations. All information about the opening must pass through that representation, as in the [two-entry test](TRINE.md). The detector can use its own randomness. Allow either a separate measurement per requested count, or one repeated channel followed by one fixed measurement. In the latter case the description must carry all memory between calls.

## An earlier reading at H alone

There is a shorter way to identify the opening when H is allowed to count from its first payment. In **groups 1, 3 and 5** read the two individual reply bits on C and D. Here each bit records whether there was a reply in that group, before the next triple. Read the three pairs in order. The same lookup works at both levels without giving H the orientation.

| Opening | Orientation 1 | Orientation 2 |
|---|---|---|
| X+ | 111101 | 110100 |
| Y− | 111110 | 111000 |
| X− | 100010 | 100010 |
| Y+ | 010001 | 010001 |
| Z++ | 000000 | 000000 |
| Z+− | 111111 | 111100 |
| Z−+ | 010101 | 010100 |
| Z−− | 101010 | 101000 |

The fifth group ends before H's sixth triple. At orientation 1 even the first four complete groups leave X+ and Y− tied. Among fixed subsets of the ten individual bits through group five, no five positions identify every opening without an orientation label. The replay tries all 252 such subsets and checks the table against the pulse and hold records and both-controller records. It assumes the enrolled start and branch identification. The four-sign and five-sign tests below hide this early history from the detector.

## Four signs

Each entry gives the minimum dimension with separate measurements, then with one repeated channel. Classical dimension counts labels.

| Operation | Classical | Quantum | Quantum with equal matrices for equivalent opening mixtures |
|---|---:|---:|---:|
| Fixed pulse | 8, 12 | 7, 11 | 8, 12 |
| H's feedback | 6, 6 | 5, 5 | 6, 6 |
| Both controllers | 6, 6 | 5, 5 | 6, 6 |

Equivalent means the same distribution for each allowed count. The [four-branch bounds][calibration] impose the last column's equality on mixtures of initial openings. The middle column permits matrices that give the same answers to all these questions and differ on an unasked question.

**The odd strings.** X and Y give odd parity. Write $a$ for agreement of A with C and $b$ for agreement of C with B, using $+$ for agreement. At zero turns $X_s$ fixes $a=s$ and splits $b$ fairly. Likewise $Y_s$ fixes $b=s$ and splits $a$ fairly. Each cell $(a,b)$ emits its two complementary odd strings equally. One turn sends $(a,b)$ to $(b,-a)$ in distribution. These rules fit every measured count.

Four classical labels suffice by storing the cell. They are necessary. A label used on several rows contributes a positive rectangle of rows and cells, since every such row can emit each of its possible cells. The four rows contain eight occupied entries and each positive rectangle covers at most two. Each row has two cells, two distinct rows share at most one, and no three share one.

**Three quantum dimensions suffice.** Use four coordinate vectors $e_{ab}$ and work in the three-dimensional subspace where coordinates sum to zero. Prepare the unit vectors

$$
 x_s=(e_{s,+}-e_{s,-})/\sqrt{2},\qquad
 y_s=(e_{+,s}-e_{-,s})/\sqrt{2}.
$$

Use the coordinate measurement restricted to the subspace. Its effects $P e_{ab}e_{ab}^* P$ sum to the identity there, with $P$ the orthogonal projection onto the subspace. Split each cell fairly between its complementary strings. The coordinate permutation above preserves the subspace and gives the repeated channel.

**Why the third dimension matters.** Opposite X preparations have orthogonal supports, as do opposite Y preparations. An effect with probabilities one and zero is identity and zero on the respective supports. In dimension two either opposite pair would therefore span the same space. On this space both agreement questions would be sharp projections. They are marginals of one measurement. Each joint effect is bounded by each corresponding projection and supported in their intersection. The four intersections are mutually orthogonal and all occur. This requires dimension at least four, excluding dimension two.

**What matrix equality adds.** The balanced X and balanced Y mixtures agree for every count. Their matrices in the construction differ, for example in the $(++,+-)$ entry, which is $-1/4$ for X and zero for Y. Requiring equality forces both opposite pairs to span the same support in any dimension. Restricting the joint measurement to that support gives the four-intersection argument there. The diagonal cell model attains four and respects every mixture identity because its cell weights are measured.

**The Z openings.** Initial even parity separates these from X and Y. Let $z$ denote A's agreement with B. Under either feedback rule the two Z distributions indexed by $z$ stay fixed. Under fixed pulses one turn distinguishes all four $Z_{z,p}$, where $p$ is A's agreement with C after that turn. Thus the initial Z space costs two or four additional dimensions respectively. For separate measurements assign a label to each distinguishable opening in this sector.

A repeated fixed pulse also needs four dimensions for the states after one pulse on Z. The report distinguishes those four and gives odd parity, separating them from initial Z. A further pulse gives even parity, separating them from initial X and Y, which stay odd. Use a permutation $E(z,p)\to O(z,p)\to E(z,-p)$, emitting the measured initial distribution at E and the one-pulse distribution at O. This attains the bound. The zero-turn report fixes all odd cell weights and the initial weights by $z$. For fixed pulses, subtracting the odd sector's predicted contribution at one turn fixes all four Z weights. Thus these diagonal constructions respect the stated mixture identities.

## Five signs

At zero turns the following decoder works at every sampled start, with no start label.

| Four-sign parity | Further condition | Opening |
|---|---|---|
| Odd | $V=D$ | X with sign given by A's agreement with C |
| Odd | $V\ne D$ | Y with sign given by C's agreement with B |
| Even | Any | Z with signs given by A's agreements with B and V, in that order |

For example, on X+ the [reply words][counts] give $C_j=A_j$ and $D_j=C_{j+6}$. After one joint turn, D takes A's earlier word and C takes B's, two exchanges ahead of A. Thus $C_{j+6}=A_{j+8}$ on the earlier word, giving agreement with D. Under H's feedback the first pulse moves C back two and D forward two. Then D takes A's phase and $C_{j+6}$ takes A's complementary phase four exchanges ahead. H can make this comparison from its own two branches.

Six is the shortest **nonoverlapping forward lag** for distinguishing all openings by appending signs from one further four-exchange window. On both X+ and Y+ the first quartet 0001 occurs with 1110 four exchanges later and with 0001 five exchanges later. Even the full second quartet leaves a tie at each of those lags. At six a single additional bit suffices.

| Five signs, all three model classes | Separate measurements | Repeated channel |
|---|---:|---:|
| Fixed pulse | 8 | 12 |
| H's feedback | 8 | 8 |
| Both controllers | 8 | 12 |

The decoder forces eight orthogonal initial supports. Eight labels giving the corresponding laws suffice with separate measurements. For a repeated channel use the following additional histories.

* For fixed pulses take one turn on each of the four Z openings.
* For both controllers take one and two turns on each of X+ and X−.
* For H's feedback the initial eight suffice.

The [replay](arms.py) checks every pair among the selected histories. Their report supports are disjoint either immediately or after one further use of the same channel. Hence their input supports are orthogonal, since a channel followed by a measurement defines a measurement on its input. For attainment, label each distinct five-sign distribution across the five counts. The replay checks that there are exactly as many labels as selected histories and that the observed successor is a permutation of these labels. The opening decoder makes all mixture weights observable, so matrix equality adds no constraint.

Run `python3 -IBS arms.py`. The reader uses the [archive checks and buyer records][reader], including the [fixed and hold runs][fixed], [feedback choices][probe] and [joint runs][joint]. It counts arrivals between each buyer's issue groups. A [longer path](../community/path/FOUR.md) shows how a total after clearing can hide a late reply. The extra sign is a retrospective comparison on these records. The dimension bounds concern these requested reports. They establish neither a microscopic quantum carrier nor a clock rate in physical units.

[apparatus]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/README.md
[calibration]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/CALIBRATION.md
[counts]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/COUNTS.md
[local]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/local.py
[reader]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/check.py
[fixed]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/poles.json.gz
[probe]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/probe.json.gz
[joint]: ../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/rails/cycle/arms/local.json.gz
