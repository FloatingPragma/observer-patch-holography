# Which radial trajectories fit the collider's five readings?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../coupled/ELECTRIC_READERS.md)

Observer 0 measures five pairs of complementary optical ranges. If acquisitions are equally spaced in an assigned time coordinate, **every affine and every constant-acceleration radial track fails**, even allowing the source names to exchange between any two acquisitions. This holds in all 48 level-202 and 16 level-13 configurations. A cubic passes in all 64. A fifth spatial harmonic measured at two held-out acquisitions independently rejects the quadratic prediction. These conclusions concern commissioned optical heads in a ten-unit guide. [Acquisitions and changed drives](acquire.mjs) · [Measured counts](result.json)

## What returns to the observer

The two heads occupy native stations 1597151117 and 1597151114 on level 202, and 11 and 10 on level 13. Each head steers a lamp with a prescribed bearing and range. The aperture has five radial channels, eight angular channels and one transverse channel. Their records include positive counts, pointer-stream identifiers, first bits and return routes. Both arms exchange the assignment of the prepared sky at the separated depths. The complete radial records agree across arms at every epoch. A further control exchanges both heads' *complete* optical settings, keeping the native stations and routes fixed. All 8,960 returned channel records agree with their originals. The response is a sum of the two lamps' contributions, so exchanging their settings independently at any subset of the five epochs also preserves the records. The sources carry no optical name through the sequence. [Released player and instrument](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/docs/LSS/campaign-volume-pair-core.js) · [Collider preparation and range law](https://github.com/muellerberndt/large-defect-collider/blob/a08d3f44a9f9a5b7c048dfb73780d8423566e2f6/science/VOLUME_PAIR.md)

Each radial detector reports four blocks of 65,536 binary readings. Its two signed reference lamps determine offset and positive gain. For equal brightnesses at depths $r,10-r$, put $x=2\cos(\pi r/10)$. Calibrated first and third harmonics obey $R_3/R_1=x^2-1$. This gives an interval for the near depth, with the far interval obtained by reflection about five. The reader reproduces all of the collider's near and far point estimates and bounds before performing the trajectory test. At each epoch the even harmonics agree with zero and the measured fifth harmonic agrees with $R_5/R_1=x^4-3x^2+1$. [Four-block counts, calibration lamps and native route books](observations.json.gz) · [Range reconstruction](measure.py)

For the trajectory test we widen the simultaneous bounds to 6,720 signed means, covering five channels times two calibrations and five acquisitions on all 64 configurations and three drives. Each signed mean has margin $\sqrt{2\log(2\cdot6720/0.01)/262144}$. The calibration uncertainty enters both the offset and gain. We allow half a quantization step in the signed optical response and round range intervals outward to millionths of a guide unit. The 99% coverage is conditional on independent Bernoulli exposures within each pointer bucket. The finite pointer uses reproducible pseudorandom draws. Comparing matched arms or drives grants no additional independent samples.

## Equal acquisition intervals

Write the five acquisition indices as $k=0,1,2,3,4$. Fix the initially near source name. Its range at each later index may occupy either measured shell. These 16 assignments and their global reflections exhaust the possibilities. The following counts are configurations admitting at least one assignment. The changed drives use the same apertures, calibration, pointer streams and bookings.

| Commissioned radial program | Affine | Quadratic or lower | Cubic or lower | Held fifth harmonic excludes every quadratic |
|---|---:|---:|---:|---:|
| Released | 0 / 64 | 0 / 64 | 64 / 64 | 64 / 64 |
| Linear passage through the shared shell | 64 / 64 | 64 / 64 | 64 / 64 | 0 / 64 |
| Quadratic approach to a radial maximum and return | 0 / 64 | 64 / 64 | 64 / 64 | 0 / 64 |

In the linear control the initially near head crosses five with constant positive range increment. In the quadratic control that same head follows $5-(0.68+0.01\sin v)(k-2)^2$, where $v$ is the variant index. It turns at its maximum radius. Its complementary head turns at a minimum under the opposite radial acceleration. These are imposed guide settings. In each arm the reader checks both stations in their registered launch order. At every acquisition each commanded range must agree with the program at that station and fall in its measured shell.

For degree $d$, take any $d+2$ indices and weights $w_k=1/\prod_{j\ne k}(k-j)$ on that subset. Every polynomial of degree at most $d$ obeys $\sum w_k r_k=0$. Conversely, on that subset this single relation characterizes the interpolation values. The allowable polynomial coefficients form one convex slab per range interval in dimension $d+1$. Helly's theorem gives joint feasibility exactly when each $d+2$-slab intersection is nonempty. The reader tests the weighted interval sums with integer arithmetic. If their interval misses zero by $g$, enlarging all range intervals by $g/\sum|w_k|$ on each side closes that constraint. The largest requirement over subsets and the smallest over assignments give the **exact** minimum enlargement of the reported integer intervals. Even the most favorable released configuration needs an extra $311371/750000$, about 0.415 guide units, to admit constant index acceleration.

For a separate check, supply only the first and third harmonics at indices 0, 2 and 4. Every quadratic predicts the two intervening ranges as $(3r_0+6r_2-r_4)/8$ and $(-r_0+6r_2+3r_4)/8$. Test both predictions under every anchor labeling against the *fifth* harmonic at the held indices 1 and 3. Their first harmonic normalizes brightness. The third harmonic at those two indices stays hidden. The calculation bounds the fifth-harmonic polynomial over each whole predicted interval, including interior extrema. At least one of the held detector readings excludes each of the 256 anchor assignments on the released drive. The controls retain the intended assignments. [Exact tests and fifth-harmonic comparisons](measure.py)

## What the acquisition clock can distinguish

The registered source triggers arrive by relay round 11 on level 202 and 13 on level 13. Every channel returns by round 23 on both boards. Those rounds are measured from a fresh launch at each epoch. No hand in this experiment links two launches. Independent reassignments of source names and unobserved durations between launches leave every within-acquisition route and pointer distribution intact.

For an explicit pair of timing assignments take the range commands recorded by the first station in the original arm through the entire passage. In level-202 configuration zero they are $r=(2.25,2.85,5,7.15,7.75)$. Preserve the full sky, occupancies, pointing settings and local records at each acquisition. Give the first and last launches the same assigned times 0 and 1,000 in both histories. Uniform radial speed assigns $t_i=1000(r_i-r_0)/(r_4-r_0)$, giving approximately $(0,109.09,500,890.91,1000)$. Assigning $t_i=1000(r_i^{3/2}-r_0^{3/2})/(r_4^{3/2}-r_0^{3/2})$ gives $(0,78.92,428.86,865.04,1000)$. The latter radial trajectory obeys $r''=-\mu/r^2$ with $\mu=2[(r_4^{3/2}-r_0^{3/2})/1000]^2/9>0$. It moves outward and slows down. Across the 64 configurations even the shortest witness interval exceeds 77 rounds. The assignments accommodate each full 23-round acquisition.

This ambiguity concerns the **scalar guide range of one named head**. The second head retains its commissioned complementary range, and bearings remain independently steered. An inverse-square radial equation for that one scalar does not imply a three-dimensional central-force orbit for the two heads. A same-side return from the largest radius could turn under inward acceleration. A reversal at *minimum* radius would require outward radial acceleration there. The collider timestamps establish neither turnaround between launches. A force or gravitational mass inference requires a freely propagating tag, a common elapsed-time reading and a demonstrated relation of the guide range to its position.

## Replay

From the OPH repository root, the default verifier reads the deposited counts without a network or collider checkout. Passing a checkout of the pinned collider reacquires all pointer records and matched controls using Node 22. The adapter verifies the registry and its six input assets against their SHA-256 commitments before running the player. Source replay requires exact counts, route records and detector hashes. Programmed and reconstructed floating-point ranges allow an absolute difference of 10⁻¹² guide units across math libraries.

```sh
package=model.candidate_laws.reciprocal_seam.openwave.row_26.collider_ranging
python3 -B -O -m "$package.measure" --verify
python3 -B -m unittest "$package.test_collider_ranging"
python3 -B -O -m "$package.measure" --collider /path/to/large-defect-collider --verify
```
