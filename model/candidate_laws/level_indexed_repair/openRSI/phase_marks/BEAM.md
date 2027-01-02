# Spending the spare at 23 changes one report at 19

**2a and 2b · Level-indexed repair, bounded Level 202, opening 1486.** On the three-probe preparation, 23 can tell from its own purchases, payments and receipts whether 19 will read an excess. On a copy it can spend exactly one spare unit with 10 before the next sponsor receipt. This removes just the selected excess. The agreed contacts at 8 and the spending limits at 19 stay fixed. This comparison identifies an available job and a timing effect. Radiation pressure still needs calibration. [Two arrivals in one fitted batch](KICKS.md#three-local-tidal-readings) would put a separate constraint on the directions that a proposed source can have.

[Reading and acquisition](beam.py) · [New mounted requests](beam.json.gz) · [Earlier preparation](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/THREE_PROBES.md) · [Source proposal](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/FIT.md)

## 23's own measurement

Use the 704 settings of [the six-mark comparison](FIVE.md) and keep 40 registered with 19. Observer 23 starts with one unit in reserve. Count sponsor receipts from 40 at 23. At the specified sponsor count, take the next complete burst of payments from 23, ending before its next intake. Count all receipts, grants in units and outgoing payments on this prefix. Write

$$
 W=\#\text{receipts}+\text{grants}-\#\text{payments}.
$$

By the unit rule this is how many more issues 23 can make without a fresh receipt or grant when permission is supplied. Separately, on receipt $K$ at 19 subtract $K-2$ from the reported count of 40. Call this excess $Z$.

Add $4s$ to the first column and $2s$ to the second. Read corresponding positions in each triple. $s$ is the preparation shift.

| Sponsor receipt at 23 | $K$ at 19 | Schedule |
|---|---|---|
| $78+(4n-1)i$ | $42+2ni$ | Regular, $i=0,1,2$ and $n=2,3,4,5,6$ |
| 78, 85, 108 | 42, 46, 58 | Uneven |
| 78, 99, 112 | 42, 54, 60 | Staggered |

**All 2,112 retrospective comparisons give $W=Z$.** They give 464 ones and 1,648 zeros. On a one the burst pays 10, 38 and 40 in that order. This comparison includes the later staggered probes where the [path-current test](../../experiments/tidal_shape/reply_area/three/echo/ring/pitch/transfer/list/click/arms/twins/exchange/CURRENT_GATE.md) can miss.

The scope matters. Use the first positions on the [separate 288 settings](LEVELS.md). The pairs $(W,Z)$ are $(0,0)$ 160 times, $(1,1)$ 64 times and **$(0,1)$ 64 times**. A report can be bright without this spare. Those 64 misses are the bright single-current preparations.

## A direct purchase and the changed reading

Take $n=2$, choice word 111, both priorities, direct route with shift zero and route through 3 with shift seven. Keep both phase commands. After each of the three marked bursts, independently choose to leave the apparatus alone or give 23 one immediate [mounted service permission](../../service.c) before the next intake. No grant accompanies a request. Resume ordinary service with the original purchases. The additional permission is an external intervention. The choice can be set beforehand. The trigger uses 23's own book.

Use all eight masks on each of the four gap-one settings. On the four gap-three controls use no requests or all three. Each of these **40 settings** gave identical readings on both traversals. These are deterministic follow-ups selected after inspecting the archived histories and a pilot purchase. There is no statistical independence claim.

On gap one all 48 requested issues succeeded. Each paid 10 and was recorded at both ends. All 12 requests on gap three were refused. Let $D_i$ be one on a successful issue and zero on a refusal or skipped request. Write $Z'_i$ for the new report excess. The unaltered copy's available job satisfies

$$
 W_i = D_i + Z'_i .
$$

In particular an earlier intervention leaves both later choices available. The schedule can remove any subset of the three excesses. The equation is an identity of readings on these settings.

For example use ordinary priority, direct route and the hold command. At 23 the prefix ends at entry 241. The additional permission pays 10 as 23's issue 122, received on 10's receipt 62. It places this payment before the next payment from 40 reaches 23. Without the request, 23 makes the same payment after that receipt. On 19's receipts 42, 46 and 50 the reports change from $(41,45,49)$ to $(40,45,49)$ if only the first request is made. Spending limits on stopped copies at those receipts are $(396,379,362)$ either way.

For every successful request the local order of one issue to 10 and the next sponsor receipt at 23 reverses. Tracing matched payments backwards from $K_i$ at 19 gives 40's latest working issue numbered $h_i+W_i-D_i$, where $h_i$ is the selected sponsor count at 23 including the shift. This identifies how far the news gets. Every other report at 19 stays fixed. The complete journal digest and reports at 40 stay fixed. So do the grant log, all three spending tests at 19 and the complete signed payment words at 19, 8, 21, 38 and 40. Only the order in the signed words at 23, 10 and 3 changes. At every observer the multiplicities of all signed entries stay fixed.

## A quantitative limit on a source calibration

On a fixed gap-one setting let $L$ be any function of these unchanged readings, including arbitrary charges by directed link and payment ordinal. Suppose one proposes that $L$ accounts for the total cost of the three pulses to tolerance $\epsilon$, with a common baseline $C$ and fixed costs $E_i$ per excess. The comparison is
$$
 \left|L-C-\sum_{i=0}^2 E_i Z'_i\right|\le\epsilon
$$
on all masks. Then $\sum_i |E_i|\le2\epsilon$. The eight masks realize the whole binary cube, so subtract the minimum predicted cost from the maximum. The bound is sharp since one can center at the midpoint. An exact identification of this sort forces every extra cost to vanish. A payment with an order-dependent cost, a compensating channel, a cost of the extra permission or a separately prepared beam evades the premise. In particular this bound supplies no limit on the energy in joules of a real beam.

## A source comparison independent of a gravity fit

At the marked arrival on 8 to 19, compare an independently calibrated normal force per area on an absorbing test surface, after matching direction, local velocity, efficiency, pilot and background. Take a dark control and the gap-one copies with the first job left alone and spent early. Use a local oscillator independent of the pilot to measure its frequency $\omega$ at the event. In light-speed-one units, for a collinear null flux $T_{ab}=\rho\,b\,k_a k_b$, the normal pressure is $P=\rho b\omega^2$ at normal incidence. Indeed a unit normal $n$ along the ray in this frame has $|k\cdot n|=\omega$. A complete absorber receives this normal momentum flux. A finite exposure requires a known profile or an explicit variation bound. These are additional calibrated measurements.

| Proposed contribution to $P/\omega^2$ | Dark | Left alone | Spent early |
|---|---:|---:|---:|
| Ideal signal with no extra stress | 0 | 0 | 0 |
| Pulse tagged by the original available job $W$ | 0 | $\rho$ | $\rho$ |
| Pulse tagged by the surviving excess $Z'$ | 0 | $\rho$ | 0 |

The last two choices are separate hypotheses for extending the original preparation to the new settings. A prepared plane pulse would require matching boundary data. A local permission cannot be assumed to control a whole plane. The first contrast checks for pressure, and the second asks which tag transfers. If each normalized reading has absolute error at most $e$, a positive excess over the dark control greater than $2e$ resolves a positive contribution under the matching assumptions.

**One smaller test for the sign.** A calibrated momentum impulse per area during an ordered interval of pilot phase suffices. For a fixed normal maintained by the test apparatus, the integrated excess is $\int P\,d\tau=\int\rho b\,\omega\,d\phi$, since $d\phi=\omega\,d\tau$. It is strictly positive for a positive pulse overlapping a nonzero phase interval and zero for the ideal signal. This uses the matched, background-subtracted impulse and positivity of frequency. It needs no conversion of the receipt or phase spacing into proper time. An impulse alone leaves the local pressure scale open.

With the null tensor, coupling and other source assumptions of FIT, the same measured excess pressure predicts $-\operatorname{tr}K=\kappa P$ for a momentarily comoving free triad by the null Einstein equation. Without the null tensor assumption a single pressure component does not determine the trace. The [five-frame theorem](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/FiveFrameTidalTrace.lean) uses calibrated stress contractions, entropy, fixed-volume area and stationarity bounds. No such five measurements follow from the spare-job count. Neither pressure, proper frequency nor free acceleration was acquired in these records.

## Replay

Run `python3 -IBS beam.py` here. With the native simulator dependencies use `python3 -IB beam.py --reacquire` to rebuild the 40 settings on both traversals. The ordinary three-probe and two-reading archives are checked by their decompressed digests. The new archive stores each opening, request mask (low bit first), prefix lengths, response codes, successful paired receipts, grants, signed books, sponsor reports and digests, and stopped tests. Its decompressed SHA-256 is `8f272a4004cad26d503c7c5ec2496f14af8abc68a16f9d8c87957973f217c858`.
