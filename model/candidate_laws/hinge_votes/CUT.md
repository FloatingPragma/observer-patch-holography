# Can a clock forget the messages?

[Hinge Votes](README.md) · [Plan](CUT_PLAN.md) · [Reading](cut.py) · [Releases](cut.json) · [Checks](test_cut.py) · [Operator checks](test_reachable.py)

**One bit from the boundary and two readings of the hand give the number of free turns in up to three versions.** For four versions two actual releases can give the same answer to both instruments while the free turns differ by four. Across a whole sphere any two homes can compare their total turns without asking for the boundary bit. They need a matched release.

The same bit fails a different test. On the full port carrier a decoder that perfectly recovers an unknown quantum input from the messages alone also undoes the free turn. This holds even with the first report fixed and that bit known. The law uses a classical instrument. Quantum recovery is a proposed remedy tested here.

Changing two corner votes changed later waves at every home and moved no dial. These comparisons concern the supplied hand. They give no calibration of proper time, modular flow of the field or physical energy. The final law remains open.

## 2a · A comparison across the boundary

On the [native receiver](INTERFACE.md) read the two calibrated dial bins at each end of an interval. The [calibration](native_hand.py) distinguishes every integer turn index from $-2N$ to $2N$ on the tested spheres of $N$ homes. Each of the $N-1$ other homes contributes at most one signed turn and the free drive contributes at most one turn per new version. Thus both endpoints lie in range. Subtract the indices to get $d$.

Supply the contact chart and the interval in local versions. A home can take the new origins $B$ by distance alone. Hide the intermediate dials, incoming reports, wave and the operation of the free drive. Let $z_j$ be the product of the three incoming signs of the first report at $j$. For $m$ new origins and $r$ free turns the hand gives

$$
d=r+\sum_{j\in B}z_j=r+m-2b,\qquad b=\#\{j\in B:z_j=-1\}.
$$

One bit gives the parity of $b$. For each contact leaving $B$, take the incoming sign **at the outside end**, available in that home's own first words. Multiply these signs to obtain $u$. If there are $e$ such contacts, $B$ has $f=(3m-e)/2$ internal contacts. Each internal contact contributes one minus sign to the product of the tags. Each boundary contact reverses sign between its two ends. Therefore

$$
(-1)^b=(-1)^{f+e}u,\qquad r\equiv d-m+2b\pmod4.
$$

The result needs a comparison among the exterior homes. One bit is the size of their joint answer. Collecting it may require many transmissions, and this calculation gives no deadline for its arrival. For one version the parity of $d-m$ already suffices. For two or three versions the residue gives the unique count between zero and the length of the interval. It need not say which pulse was missed.

### A limit with identical endpoint readings

Use Level 0 and seed 14170920 at home zero. Suppress every free pulse. In a separate release reverse the three opening sides at home 6 and enable the first four free pulses at each home. Both releases settle. Home zero's full first page agrees. So do the two dials at the following endpoints.

| End version from zero | Free turns in the two runs | Dial change in both | Exterior products |
|---:|:---:|---:|:---:|
| 2 | 0 and 2 | 1 | $+1,-1$ |
| 4 | 0 and 4 | 6 | $+1,+1$ |

Thus some two-version comparisons need at least one additional bit and one always suffices. The four-version example rules out using this particular product alone at that length. The other reports can distinguish the runs.

## 2b · Comparing entire journals

Each home $i$ adds its own first tag $z_i$ to its final dial index $n_i$. In one settlement each home has received every other first report once. With $r_i$ free turns the transmitted number is

$$
n_i+z_i=r_i+Z,\qquad Z=\sum_j z_j .
$$

Subtract the two transmitted numbers. The unknown $Z$ cancels even with different lengths of the two books. For the two Level 0 releases above, all twenty transmitted numbers are four in both runs. Their offsets are four and zero. The compressed comparison loses the common change. Pooling all individual tags would give $Z$.

We repeated the comparison under four settings. Both ordinary openings use the free turn. On the first opening we also suppress all turns or allow a turn at home $h$ on new version $v$ only when $(h+v)\bmod5$ belongs to $\{0,1,3\}$. This intervention affects only the instrument. All waves and arrivals agree with ordinary operation on the same opening.

| Level | Homes | Windows per setting | Pairs with unequal totals, ordinary | Pairs with unequal totals, intermittent | Offset change on switching openings |
|---:|---:|---:|---:|---:|---:|
| 0 | 20 | 240 | 0 | 0 | $-4$ |
| 1 | 80 | 2,400 | 0 | 1,536 | $-4$ |
| 2 | 320 | 19,740 | 27,600 | 30,000 | $+8$ |

All 89,520 overlapping windows of lengths one to three gave the correct count. Reversing the product gave a wrong answer every time. In 52,032 windows it was still in range. All pair differences agreed within each opening. Mixing openings shifts the inferred difference by the last column when the minuend uses the second opening. These are exact checks of the instrument in its calibrated bins. The windows share records.

## 2a and 2b · Which change moves a hand?

Use the first readings of the ordinary opening to recover the settled signs. Prepare the quiet opening with those signs and no initial failures. Invert the [tree repair](prepare.py) to mark just the two corners whose incident sets of homes are farthest apart. The first pair in address order is 0 and 11. Their nearest incident homes are 3, 9 and 21 contacts apart respectively on Levels 0, 1 and 2. Run the entire repair again.

Each corner touches five homes. A local launch square $5\sum_i q_i^2$ follows from the magnitudes in positions 0, 4 and 8 of the first report, counting from zero. Changing one of the three values from two to three adds 25. Thus the ten homes gain 250 units in total. Later waves changed at all 420 homes across the three spheres, including all 390 outside the launch regions. **No dial changed at any version.** Reversing the three sides of home zero instead preserved every launch square and changed the dial at least once at every home tested.

The first exclusion holds for every feasible change of opening failures at fixed settled signs and chart. Every tag depends only on those signs. The version and slot of each copy follow from the chart. The hand therefore receives the same commands in the same order. Even replacing the dial by a complete reading of this motor would miss that change. The wave can still respond, and the [time spent processing](CONTACT.md) is unresolved. A comparison between preparations is a calculation on the law.

## 1 · Which operators the traffic can produce

The [earlier bound](GATEWAYS.md) allowed any sequence of sixty signed pulses on two gateways. Here fix the receiver's first report and the parity of the number of negative tags. Use only its actual delivery order. On every tested home the traffic already spans a space containing **every free rotation**, separately for either parity.

1. Reversing all sides incident to home $j$ in the opening preserves all corner votes, hence all tree reversals. It changes exactly the tags of $j$ and its three neighbours. Exclude switches at the receiver and its neighbours to keep the receiver's first report. Restrict the remaining switch columns to the new origins. Binary elimination gives full row rank on the prefixes below, so every string of signs occurs. These are possible openings. No frequency claim about the seed generator is needed.
2. The first two versions bring one and two messages per slot respectively. Consecutive signs on one axis add in the exponent. For 292 homes without opposite gateways use these two versions. For the remaining 128 include a third version with slot sizes $(3,3,2)$ or $(4,3,2)$. In that version let the last two signs cancel. Use exponents $-1,1$ on a slot of size three and $0,2$ on the slot of size four. This subset suffices.
3. Put $Q=-\sum_iD_i^2$ for the twelve [generators](GATEWAYS.md). Exact arithmetic in $\mathbb Z[\phi]$ checks commutation with every generator and annihilation by the polynomial with simple roots $144,16+8\phi,24+12\phi$. Symmetry, dimension thirteen and the two coefficients of the trace give multiplicities $2,3,8$. On the first plane all generators give the same turn. Every product lies in the direct sum of the two-dimensional span of the identity and the rotation generator on that plane, and arbitrary matrices on the other two spaces. This gives an upper bound $2+3^2+8^2=75$ and includes the free rotation, which fixes the latter two spaces.
4. Sort the possible products by the chosen parity. Flatten each matrix into a row. In each class a minor of order 75 excludes zero using interval exponentials and determinants at 256 bits. Floating point selects the minor only. The [check](test_reachable.py) reduces ordered charts by proper cell turns, which conjugate the generators. Hence each class spans the entire space in step 3. Separate full releases realize chosen sign strings on both kinds of charts.

## 2a · What the bit cannot protect

Fix the same first report and bit. Suppose an encoder and decoder restore **every unknown logical input** after any reachable traffic product $W$ in this class. For each pure input, every Kraus branch after $W$ must lie in the line of that input. This follows by positivity of the sum of branch outer products. By linearity the same holds for any operator in the span. For a unitary in the span preservation of trace fixes the recovered state. This argument also allows an untouched auxiliary register.

Appending any number of free turns to $W$ stays in the space of step 3. The turns commute with the traffic. Thus this same recovery returns the input unchanged with or without those turns. It cannot transmit a nontrivial logical rotation from that drive. The result concerns exact correction at the end of the stated prefix. It leaves approximate correction, intermediate interventions and further information open. Reading a known initial dial with a comparison has a different task and succeeds as above.

## Replay

The [receipt](cut.json) uses ordinary seeds 14170920 and 14170930 plus the level. It records the native chart digests and [page hashes](INTERFACE.md#replay). Every release runs to settlement in both delivery orders. These are OPH Hinge Votes runs with the stated apparatus.

~~~sh
python -m model.candidate_laws.hinge_votes.cut
python -m pytest -q model/candidate_laws/hinge_votes/test_cut.py model/candidate_laws/hinge_votes/test_reachable.py
~~~
