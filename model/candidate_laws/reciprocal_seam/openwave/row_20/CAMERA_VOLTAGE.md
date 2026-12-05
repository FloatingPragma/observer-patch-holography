# Voltage and route memory on the Level 202 camera

**Which faces are live?** The closed route remains stationary on the declared camera. With the full mounted radius-7,904 face registry, five distinct enrolled faces meet that same ten-seam rim and four give nonzero magnetic readings on the first kick. Use the camera result with its stated incidence. [Full-registry check](../row_26/stationary_source/README.md#control-the-source-release-all-incident-faces)

A released charge can return to its starting station and leave a permanent signed reading around its route. On the 901-owner camera, a meter connected to two of those stations reads zero voltage difference between the returned and parked preparations. Moving the same charge across one seam gives a positive reading, and reversing that move reverses the reading. On six separate catalogue-selected preparations the voltage predicted from the charge placement agrees with two independent ways of combining the observers' electric readings. [Closed-route experiment](route-memory.json) · [Six receiver measurements](terminal-voltage.json)

## What survives a free wait?

Open every enrolled six-seam circuit on the radius-24 camera centered at address offset 1557806886. The public records specify the contacts. Opening the faces and booking a transfer are experimental interventions. At every strict birth compare fresh copies with opposite sharp heralds. Both collar outcomes contribute to each herald. On a matched copy commission that birth first, then book a transfer from either donor to each other enrolled neighbor supplied vacant at the swap. These are possible interventions after a herald. With the receiver vacant from the start on the frozen enrolled calendar and other spectators singly occupied, an earlier contact consumes the double in 24 of 126 wide-camera bookings and one of five narrow-camera bookings. At rank 49 this happens with receiver 1557806149, whose rank-45 service precedes the herald. The launch difference is one signed charge unit along the one- or two-link path. [Native camera](../row_04/phase-aperture.json) · [All launches and squared norms](camera-electrostatics.json)

| Camera radius | Enrolled seams | Independent cycles | Open face rank | Stationary cycle dimensions | Births with a stationary circulation | One-hop bookings with a stationary circulation |
|---|---:|---:|---:|---:|---:|---:|
| 8 | 131 | 26 | 20 | 6 | 1 of 2 | 5 of 5 |
| 24 | 1,148 | 254 | 188 | 66 | 34 of 37 | 123 of 126 |

Let $D$ be signed divergence on the enrolled seams and $C$ the oriented boundary of the opened faces, so $DC=0$. Each seam has unit weight. For a sharp electric launch difference $j$, the voltage gradient $g$ is the unique gradient with $Dg=Dj$. Write $j=g+p+f$, where $f$ is the orthogonal projection onto the active face boundaries and $p$ has both zero divergence and zero face circulation. Although $C^Tp=0$, a closed route outside the active face span can have a nonzero sum of $p$. The calculation obtains the projections using exact rational solves on the graph cycle and active face bases. Each published squared norm is rounded down in millionths of squared charge units. The zero classifications use the exact norms. [Projection and native current calculation](camera_electrostatics.py)

The field advances by $B_{n+1}=B_n-hC^TE_n$ and $E_{n+1}=E_n+hCB_{n+1}$ with $h=1/3$. Thus every increment of $E$ belongs to the active face span. The magnetic words are bounded: on each nonzero squared singular value $\lambda$ of $C$, the recurrence has two distinct unit-modulus roots because $0<h^2\lambda\le12/9<4$. The zero modes are constant. Summing the first update over $N$ ticks gives $C^T\overline E_N=(B_0-B_N)/(Nh)$. On the active face span $C^T$ is injective, so the active part of the mean tends to zero. The measured mean difference tends to $g+p$. Only the ordinary births at ranks 13, 16 and 28 have $p=0$ on the wide camera. Five of the eight births that retain local phase visibility also retain a stationary circulation. [Exact tests](test_camera_electrostatics.py) · [Local phase experiment](../row_04/RELEASED_PHASE.md)

At rank 2, the sharp outcome on 1557803337–1557806214 selects a negative unit at the first station. On matched copies, carry the stock six booked hops to a ten-seam circuit, traverse it in either direction or wait for ten services, then return along the approach. One native field update follows every service in each arm. The ten circuit seams belong to no opened face. Every terminal stock and enclosed charge agrees, but the electric differences sum to $+30$ or $-30$ electric thirds around the circuit at every subsequent free tick. The other 1,138 enrolled seams and all 188 magnetic faces agree. The quadratic electric reading on the rim exceeds its parked value by 45 squared thirds for either orientation on the blank reference. Adding a common third to each rim link gives excesses of 75 and 15 on the two routes, even though their terminal charges coincide. A neutral launch gives zero. Traversing an open hexagon instead changes 21 electric readings and four magnetic ones at reunion, with no change on the ten-seam meter. Commissioning the ten-seam circuit itself as a face changes its $+30$ difference to $-10/3$ after one tick. [Routes, complete controls and calibrated two-terminal reading](route_memory.py)

## Reading voltage from signed contacts

Two stations $u,v$ calibrate the weights of their meter using only the enrolled geometry. Ground $v$ and solve $DD^T\psi=\delta_u-\delta_v$. Every station can check its unit-current balance. The apparatus combines signed seam readings into $V_{uv}=(D^T\psi)^TE$. If $\phi$ is the grounded solution for the actual charges $DE$, then $V_{uv}=\psi^TDE=\phi(u)-\phi(v)$. Every circulating field cancels from this read at each tick. The weights and the rule for sharing readings are declared parts of the instrument. A single physical probe's mechanical response would be a different observation. At 1557803648–1557803651 the closed and parked charge routes give the same voltage, while the open hop and reverse give opposite contrasts of magnitude 2.635611 electric thirds. [Exact calibration](voltage.py) · [Route records](route-memory.json)

A second apparatus chooses routes without solving the voltage equation. Start a simple random walk at $u$ and stop on reaching $v$, erasing loops as they form. Sum the signed seam readings on the resulting path, using the same path on the two matched sharp copies. This samples the $u$–$v$ path of a uniform spanning tree. The expected oriented path is the calibrated unit current: each path sends one unit from $u$ to $v$. Removing a path edge leaves a spanning forest with two components, one holding each terminal. All edges reconnecting this forest contribute the signed gradient of its component indicator to the sum over trees. The mean is therefore a gradient with the required divergence. [Wilson’s sampling construction](https://doi.org/10.1145/237814.237880) · [Complete small-graph tree enumeration](test_terminal_voltage.py)

Bernhard's catalogue selects lower-Z and upper-Z representatives at each of three Level 202 settlements. Those signs come from the terminal material readout. A separately prepared sharp electric cohort records an outward swap and its inverse. To read a held charge, prepare the two sharp birth alternatives with a common charge-balanced field, send the marked stock to the third receiver, and park the inverse during the free wait. The forming partner holds the other half. Immediately after birth, the upper-minus-lower charge difference is $+3$ thirds at the source and $-3$ at the forming partner. The outward swap moves the $+3$ difference to the receiver. The calibrated voltage agrees with its charge-placement forecast at zero, one, three and eight free field updates. Its invariance follows from $DC=0$. [Preparations and signed detector](terminal_voltage.py) · [Archived terminal records](../row_04/catalogue-phase.json)

On matched copies, execute the immediate native inverse before any field tick. In each of the two sharp branches the initial material and field readings return exactly. The same two stations then read the prebooking voltage contrast on all six preparations. For the upper-Z catalogue representative at radius 2,582, the archive's electric cohort selects the lower primary herald. Its source link reads $0,4,0$ thirds before, during and after the exchange. The table gives the upper-minus-lower voltage contrast in electric thirds. [Both booking directions and detector banks](terminal-voltage.json)

| Settlement radius | Catalogue sign | Formation rank | Outward forecast | Sampled outward mean | Before booking and after inverse |
|---|---|---:|---:|---:|---:|
| 2,582 | Lower | 22 | 3.245379 | 3.316406 | 1.622690 |
| 2,582 | Upper | 7 | 3.084628 | 3.145020 | 1.547653 |
| 3,000 | Lower | 1 | 3.842480 | 3.927246 | 1.974713 |
| 3,000 | Upper | 24 | 3.482862 | 3.477539 | 1.847371 |
| 7,904 | Lower | 17 | 3.092711 | 3.079834 | 1.546410 |
| 7,904 | Upper | 4 | 4.748547 | 4.803223 | 2.337331 |

At launch each simple path reads 0, 3 or 6 electric thirds. A reading of 6 requires both delivery-path edges to belong to the sampled tree. In the matrix-tree determinant, differentiating once in each edge weight counts the trees containing both. Dividing by the tree count gives the determinant of their $2\times2$ transfer-current matrix. The voltage mean fixes the probability of reading 3 and normalization fixes the remaining probability. On the lower-Z radius-2,582 specimen the single-edge outcome has exactly zero probability. With 4,096 sampled paths per specimen, the largest discrepancy among the 18 bin frequencies is 0.01647. Under independent path sampling, Hoeffding bounds and a union bound give simultaneous 99% coverage for all six means within 0.2 thirds and all 18 frequencies within 0.04. [Full predictions, counts, addresses and manifest digests](terminal-voltage.json)

## Does the voltage follow inverse distance?

The rank-49 sharp birth puts a negative unit at 1557806150. On matched preparations put three compensating colour thirds on distinct stations 18 enrolled hops away. Across the 52 preparations each reference station carries the same mean charge. The aperture has 894 stations in the source component and its nearest camera boundary is 19 hops away. Ground the voltage at the charged station, average all station potentials on each shell, then use only hops 4 and 8 to fix $A+B/r$. This tests the enrolled-hop distance and the declared shell average. [Sharp sources, shell reader and controls](camera_shells.py)

| Enrolled hops | Mean potential | Forecast from hops 4 and 8 | Excess over forecast |
|---:|---:|---:|---:|
| 9 | 1.372858 | 1.370391 | 0.002467 |
| 12 | 1.478026 | 1.433610 | 0.044416 |
| 17 | 1.623731 | 1.489391 | 0.134340 |

All nine withheld means at hops 9 through 17 exceed the inverse-hop prediction. Voltages use whole-charge units and unit seam weight. With the reference moved to hop 10, the hop-9 excess becomes 0.009066. With the same reference stations on the radius-16 aperture it becomes 0.009781. A separate layered graph with an exact $A+B/r$ profile passes the same test under both source signs. [Every shell, extremum and reference position](camera-shells.json) · [Inverse-distance control](test_camera_shells.py)

The first, middle and last withheld shells also test the shape without choosing an amplitude or offset. Denote the mean potential at hop $r$ by $V_r$. Every profile $A+B/r$ satisfies

$$
V_{13}-\frac{9}{26}V_9-\frac{17}{26}V_{17}=0.
$$

Calibrate a meter by spreading those three signed coefficients uniformly over the corresponding stations. Apply its seam weights to the signed field readings on the same 52 sharp preparations. The result is $-0.03156373236$ in whole-charge potential units, in agreement with the contrast computed from the exact shell means. The absolute coefficients sum to two, so **every** $A+B/r$ misses at least one of these three means by **more than 0.01578186**. The layered inverse-hop control reads zero on the same comparison. This result uses the declared hop ruler and finite reference shell. [Field readings and exact error bound](camera-shells.json) · [Detector controls](test_camera_shells.py)

The internal row-20 assessment is **Partial**. Observers recover a charge-sourced electrostatic potential on the finite charts, including in the presence of permanent circulation. Mapping the far-field readings to an independently surveyed physical radius is a separate premise. These measurements supply neither that map nor a value of the fine-structure constant. [OpenWave criterion](https://github.com/openwave-labs/openwave/blob/f08908e375eae6a8cf11414a4c535c69c62a7cd1/MODELS.md#simplest-test-per-criterion)

The three native manifests for release `20261203-electric-seams-v1` are radius 2,582 (`51ae4864b4f0fc8c6ad85a5cbd39d03dea83904c1167f4027500914d001621f1`), radius 3,000 (`4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`) and radius 7,904 (`c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`). The numeric station identifiers are offsets from each manifest’s address base. All route and camera experiments use the radius-7,904 release unless their settlement is specified. [Archive and reacquisition commands](../row_04/RELEASED_PHASE.md)

From the repository root, replay with

~~~sh
row=model.candidate_laws.reciprocal_seam.openwave.row_20
for experiment in camera_electrostatics route_memory terminal_voltage camera_shells; do
  python -B -O -W error -m "$row.$experiment" --verify
done
~~~
