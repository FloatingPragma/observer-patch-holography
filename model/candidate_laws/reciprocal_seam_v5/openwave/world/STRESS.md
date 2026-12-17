# The second visit at 796

**Which entropy?** This test uses a selected field register. The
[local exchange test](LOCAL_EXCHANGE.md) compares it with the reports
of two pairs. The [overlap experiment](LENS.md) measures a boundary
count independently of an interior detector.

The [full comparison](DETECTOR.md) extends this experiment to all
432 field patterns. The second visit distinguishes all 98 matched
pairs. [Four other readings](ELIGIBILITY.md) select the entropy slope.

**2a · Source.** On prepared v5 copies, 796 can distinguish two mixtures
with equal mean primary electric work and equal return frequency at 1104.
On the main route, recording every tag position after each complete list
instead makes their position histories identical for **any** duration.

**2b · Geometry.** A stationarity test can use this signal to specify the
required **independent** area response at matched volume. The signal alone
establishes neither area, stress nor an elapsed time.

[Replay](stress.py) · [Independent path and interval checks](test_stress.py) ·
[Receiver reconstruction](README.md) · [Release law](../../SPEC.md#release-and-detection)

## Which records?

Use the [Level 202 manifest](../../cloud/receipts/level202-r13952/manifest.json)
for job `20261216-v5-r13952-02`, shot 0, SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
Add 1,597,150,000 to each short address. In the
[central catalogue](../../cloud/receipts/level202-r13952/catalogue/central.json)
take completed contacts in observer 0's component (1118), ordered by
depth then owner pair. Number these 16 from zero. All 15 homes pass
the seven receivers' [origin check](frames.py) on all four charts.
Use the names even when projections coincide.

One archived outcome supplies the registration. On **fresh** primary copies
take each home's first incoming load and charge, use colour 1 for a
positive single, and set all incoming links to zero. Retain the archived
outgoing fluxes except on contacts 11 (790→796) and 15 (1114→1117).
The resulting signed words have fields $-3J,-4B$ on those links with
$J,B$ binary. In order 00, 01, 10, 11 the numbers of selected histories
are $d=(4,4,3,3)$. Each has eleven fair placements, hence weight $1/2048$
before selection. The first owners' incoming loads at contacts 7, 9, 10
distinguish 122, 212, 221 in every word, plus 222 only for $J=0$.
The catalogue itself gives 11 and 212.

Thin copies by word only. At the reference $q=d/14$, the Shannon entropy
$H$ of the **four words** has $dH=\log(4/3)\,dp$ nats, $p=\Pr(J=1)$.
The three load reports supply the complementary conditional entropy
$\mathbb E\log d$. Their sum is stationary at $q$. Observer 0's single
rate at contact 10 independently checks $1/4+p/12$ on the same selection.

## A clock comparison with a control

For each word, prepare a fresh spanning tree retaining its internal fields
in order. Replace the primary stocks with a single tag 5 at 1118 among
upper singles 4. This gives a common all-single input tape. Keep links
coherent through the free contacts. Count 796's visits to 790 and ask
whether 796 holds 5 on a separate copy for each stop. The exterior is
fixed within a launch and may differ across words. The stocks, selection,
tree, exterior and work supply are apparatus. There is no release of the
archived doubles.

| Omitted contacts | First visit | Second, $J=0$ | Second, $J=1$ | Second after recording all positions at the list boundary |
|---|---:|---:|---:|---:|
| 6, 15 (main) | .124774 | .312143 | .137755 | .124906 |
| 0, 6 (check) | .124774 | .443056 | .271056 | .140512 |

Both values of $B$ give each row. The main list has six disjoint layers
with 796 active at 4 and 10 counting from release, the check five with
796 active at 3 and 8. Later disjoint contacts preserve the local
answer. These are contact appointments. No absolute time is inferred.

**Why two visits suffice.** The path is 1118 → 1113 → 790 → 796.
Subtract the common launch phase. In units of $1/12$ the four relative
electric energies are $0,1,0,s$ with $s=1-2J$, by summing
$[(E\pm3)^2-E^2]/108$ along the path. The hop probability at each step
is $h=(g\sin w/w)^2$, $g=\pi/4$, $w^2=g^2+1/24^2$. Write

$$
 A(x,y)=e^{-i(g+(x+y)/24)}
 \left[\cos w+i(y-x)\sin w/(24w)\right]
$$

for staying at $x$ next to $y$ with $|x-y|=1$. The first rate is $h^3$.
At the list boundary only the four path sites can contribute to the
second arrival. A side excursion cannot rejoin before the next required
forward contact. Factoring out the same three hops gives, in order,
with $e=1$ for main and 0 for check,

$$
 A(0,1)^3,\quad A(1,0)^2 e^{-i/4} A(1,2)^e,\quad
 A(0,1)A(0,s),\quad A(s,0)e^{-i(4+e)s/12}.
$$

Multiply $h^3$ by the squared magnitude of the sum, or by the sum of
squared magnitudes for a complete intermediate position report. Recording
only the yes/no answer at 796 still lets the other three paths interfere.

**All ages, restricted instrument.** On the main tree $B$ is omitted.
Changing $J$ reverses the detuning on the 790–796 exchange and leaves
every other hop rate fixed. On a tree traversed once per link, any start
and finish allow at most one moving path. Hence every sharp position
transition in a list is a product of identical stay and hop probabilities
across the four words. Reading the full position at each boundary restarts
from a single joint word and its forced fluxes in each sector. Induction
gives identical laws even with further full position marks within lists,
classical processing or stopping based on these histories. This does not
cover reading flux, changing the tag contrast, partial quantum measurements
in place of full marks or skipping boundaries. On the check tree this
all-age argument holds only at fixed $B$.

## What the signal demands of an area measurement

For a concrete matched pair use a separate tree omitting 0, 3. Put 5 at
1104 among singles 1 and call its return row $R$ after the initial active
contact and 13 more (14 total). The **primary** work row is
$W=(19,35,28,44)/18$ in the [electric convention](../../SPEC.md#electric-work).
Choose $x$ with $\sum x_i=Wx=Rx=0$ and $x_{10}+x_{11}=1$.
The interval check gives $-.142<R_{00}-R_{01}-R_{10}+R_{11}<-.141$,
so the independent constraints determine $x$. Both $q\pm x/64$ are
positive. Their shared return is .33668834. This matches two means,
without matching the work distribution, controller or new probe costs.

Subtracting the minus arm from the plus arm, $\Delta p=1/32$ and the **main** second rate $P$
changes by $-.00544961$. Errors below .0027 per rate preserve the sign.
For example 325,000 independent selected trials per arm give simultaneous
sampling error at most .0026 with at least 95% confidence by Hoeffding.
This is a design allowance. Calibration, thinning and matching errors
are additional. The replay calculates probabilities.

If this word entropy enters a [fixed-volume stationary comparison](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean)
with volume fixed along the mixture path near the reference and
$\eta\,dA+dH=0$, the main detector requires
$\eta\,dA=1.64967082\,dP$ at the reference. A reconstruction of **both**
volume and area using only the fully marked position histories on the
main tree and the two matched means would be constant along $x$, so it
fails this test. If area is affine on the mixtures and volume matched,
the required $\eta\Delta A$ is $-\log(4/3)/32$. For a general smooth
reconstruction only the tangent follows. A physical region, proper-volume
matching, the entropy identification and an independently calibrated
area response remain open. Matching only two endpoint volumes would
leave the volume derivative open. The [exit control](EXIT.md) shows
how a proposed proxy can change sign with survey depth.

From the repository root run `python -B -m model.candidate_laws.reciprocal_seam_v5.openwave.world.stress`
and `python -B -m pytest model/candidate_laws/reciprocal_seam_v5/openwave/world/test_stress.py`.
