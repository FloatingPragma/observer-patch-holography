# Thirty copies of one stationary charge reading

Thirty disjoint arms carry the [same stationary line](EMPTY_ARM.md). Observers can permute their charged locations by actual exchanges on a connected tree. **Every permutation has identical duration and electric phase on all $2^{30}$ fillings**, including the empty mobile region. The [calculation](frame_arms.py) checks the transferred stocks, signs and fields.

## Sources and reference

Use the [Level 4 enrollment](fork.py) of `20261203-electric-seams-v1`, seed 2026120113. Run manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, journal SHA-256 `bcb6e3a640ca2d4214c754f6d02720a0b0754006203deb0b2831d1982c1e9593`. Both ends of each entrance record a strict double and vacancy becoming lower and upper with zero change on the shared link. In increasing order of the double owner, take the first available disjoint completion of the nine-site vacancy experiment in gateway order. The first path starts 10, 11, 8. Its support differs from the earlier path through 9. The program prints every owner, connector and shutter.

On replicas, join the 30 trees by 126 enrolled links. Keep 1,177 owners and 1,176 electric contacts, closing 797 others. Extra connector sites start vacant. Run the [zero-field loader](NATIVE_ARM.md) on each block under the address correspondence, accepting both collars and correcting either sharp result. During loading each block has zero net charge change. Connector readings stay zero.

Write $A$ for a path's first site and $d,d_2,d_3$ for the spare route from it. After loading, transpose $d$ with the vacant $d_3$ through $d_2$. This moves only neutral stocks. Park the lower from $A$ at $d$. In the blank all 270 mobile sites are vacant. Return the lower to $A$ on any chosen blocks. An active mobile region gains one load with charge $-e$ and the store loses it. Total load is fixed.

## The line and the clock

Enable all eight internal exchanges on every path at unit gain. Park other material. Omit the [extra load cost](LINE_IDENTITY.md). No field mode circles this tree. Let $C$ sum squared electric readings in thirds, once per link. The blank gives $C=4200$. Each active $A$ reduces it by nine. Each path's contribution to 36 times the generator above blank has diagonal $9,6,9,6,\ldots,9$ and adjacent entries $-18$. This follows by replaying the eight signed transfers on each arm. The normalized word $r=(1,0,-1,0,1,0,-1,0,1)/\sqrt5$ has eigenvalue $9/36$ above storage and $1/24$ above its [band centre](BAND_EDGE.md).

Every block retains its net charge during release. The connector fields stay zero, so the operators add. With one active arm and 29 parked, the 30 locations of $r$ give independent stationary words of the same energy. Their different electric readings belong to those words. Two active copies in $r$ cost twice the single amount. This degeneracy comes from the repeated apparatus.

## Moving the actual stocks

Supply the same coherent compression $r\to A$ on each arm, acting trivially on an empty path. Undo it after routing. Suspend release during these controls. For the routing comparison use one c4 step with $h=1/3$ after each parallel booking or hold on the participating owners' matched record counts. Assume continuing clocks, coherent scheduling and no intermediate record of the occupied arm. Each step contributes phase $-C/108$.

Contract the nearest-entrance regions of the tree to obtain 29 neighbouring pairs. To exchange a pair transpose the two $A$ stocks along the tree, then the two $d$ stocks. Each transposition swaps along its path, then retraces all but the last edge. It restores every intervening stock. The native currents return every signed link to the field of the permuted word. Each swap amplitude is $+1$.

The intermediate phase requires a separate check. For input bits $n_k$ the instantaneous reference is $4200-9\sum n_k$. Every initial charge and field is affine in these bits. Every swap permutes the charges and adds the entering charge difference to one oriented field. Squaring these affine forms keeps **all** shared-path terms. For each bare gate on arms $j,k$ the integrated excess above that reference reduces to

$$
b+\ell\cdot n+u n_j n_k .
$$

Gate zero has $u=-8280$. Subtracting both single-input phases from the pair and restoring the blank leaves $230/3$ radians. The bare transfer therefore leaves a phase even though all final fields agree.

## Cancelling the phase without reading the input

Toggle a bit by exchanging its $A,d$ contacts. A mask toggles selected bits simultaneously. Implement it by toggling the complementary set, then all arms. The two successive fillings are complements, so their squared readings sum to 8130.

1. Use masks $00,00,10,01,11$ with dwell weights $1,1,2,2,2$. The first digit toggles all arms except $k$, the second toggles $k$. Follow the input names through each permutation.
2. In each pass apply its mask, run the bare transfer and undo the mask at the destinations. For weight two follow each transfer swap by one wait. Alternate forward and reverse schedules. The reverse starts with the permuted input. Its integrated readings agree because the two endpoint costs coincide.
3. Five passes give one exchange. Each bit spends half the weighted visits in each orientation. The addressed pair visits each joint configuration twice. The integrated excess becomes $8b+4\sum\ell_i+2u$ independently of the input.
4. Bring each gate to the largest such excess, 100352, using reversible side exchanges on 13–15 and 262–268. Their changes in $C$ are 21 and 1. The program uses quotient and remainder for the dwell lengths. Fill the remaining even duration with equal exposures to the globally toggled and restored fillings, overlapping these disjoint side pulses. Include a matched identity gate.

Each gate takes 5,106 comparisons and sums 20,856,242 squared readings. To route a permutation, deliver one desired stock to a terminal arm and remove that terminal from further routing. At most $29+28+\cdots+1=435$ gates suffice. Pad with matched identities. `transfer(permutation)` takes the destination of each input in `support()` order. `schedule(i)` gives simultaneous moves and the following field-step count. The common totals are 2,221,110 comparisons and 9,072,465,270 squared readings.

The [tests](test_frame_arms.py) check all 435 pair fillings at every gate and replay selected full schedules independently. The echo temporarily moves other stored lowers. All stores return to the prescribed final filling. Copying an intermediate address removes interference. Using the bare gates leaves the mixed phase above. Omitting any separate chart pulses gives ordinary unsigned permutations, including plus on exchange of identical copies. The controls supply an address action. Interpreting that action as an observer's physical rotation requires an independently measured correspondence to spatial directions.

~~~sh
python -B -m model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge.frame_arms
python -B -m pytest -q model/candidate_laws/reciprocal_seam/openwave/row_02/dressed_charge/test_frame_arms.py
~~~
