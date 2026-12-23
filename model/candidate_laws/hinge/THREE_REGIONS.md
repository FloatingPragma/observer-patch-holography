# A changing signal stays near the release corner

[Hinge](README.md) · [Exact measurements](three_regions.py) · [Reproduction record](records/three_regions.json) · [Long persistence proof](RETENTION.md) · [Tests](test_release.py)

**At each of 256 arrivals, three groups of observers can identify which group received the excitation.** They compare only the current incoming words in a single run. The signed pattern nearly reverses after 16 arrivals and nearly returns after 32. A separate integer proof guarantees a changing localized signal for ten million arrivals. This is evidence for a stationary excitation trapped at a five-cell corner. The experiment leaves the motion, mass and particle interpretation open.

## 1 · Release and controls

Use the Level 5 sphere of 20,480 homes, the default tree rooted at corner 0 and the public screen indices. The [spectrum study](SPHERES.md) motivated testing a corner. The [reversal study](REVERSALS.md) identified available preparations. These choices were made with the earlier results known. The window and comparison lags characterize this signal. They were chosen during exploration.

Let $R$ be the proper third-turn of the screen taking corners $0,1,2$ to $1,2,0$. Carry each lane along with its home. Start with signs $s$ obtained by settling seed 321, 881 or 2. Use $s(Rs)(R^2s)$ as a new opening background. This product is invariant under the rotation and retains the required corner votes. Reverse just 0–1024 before repair. The actual one-corner-at-a-time repair restores the background and leaves four writes at each of the two homes, three everywhere else. The wave then evolves freely by the same rule everywhere. There is no further injection, reset or driven boundary.

For a placement control, repeat with the rotated eligible side 512–2304. The other comparison side 256–5120 is not a tree link for this root. For a change of law, retain the preparation procedure and change the target at all six-home corners to minus one. This affects the signing and the subsequent wave. The pair of extra writes remains the same.

## 2a · What the observers read

Take the 34 homes within four links of 0–1024 as A. Their images under the rotation form B and C. The three sets are disjoint. At the completion of triplet $t$ each group places its 102 received integers in the same order of corresponding homes and senders. Find the closest pair of the three resulting vectors by squared Euclidean distance. Identify the remaining group as the location. This decision uses no launch address, elapsed phase, earlier words or separate blank. The three candidate regions and their correspondence are supplied. Ties fail the test.

For an independent comparison of the changing profile, divide all three vectors by $3^t$. For a launch in A take $z=A-(B+C)/2$, cycling the names for the other launch. The equal background cancels by the rotation symmetry. Quote $\|z\|^2/6$ in units of the six extra unit entries at release. This is a local contrast, with no identification as thermodynamic energy. For a fraction of the total power remaining after subtracting the rotational average, the three regions together give $\|z\|^2/6+\|B-C\|^2/8$. Indeed the total squared norm after subtracting the average on the whole sphere is four. The three rotated copies of the six-entry launch are disjoint at release and the normalized propagation preserves norms.

| Rule and seed | Released group | Identified at 1–256 | Identified at 128–256 | Minimum local contrast, rounded down |
|---|---|---:|---:|---:|
| Hinge 321, 881 separately | A | 256/256 | 129/129 | 24.56% |
| Hinge 2 | A | 256/256 | 129/129 | 13.02% |
| Hinge 321 | C | 256/256 | 129/129 | 24.56% |
| Negative six-home target 321, 881 separately | A | 105/256 | 31/129 | 0.021% |
| Negative six-home target 2 | A | 84/256 | 14/129 | 0.020% |

The repeated readings are correlated. These counts describe exact paths. They are not independent trials. Seeds 321 and 881 give the same orientation on the source side. Seed 2 checks the other one. In each literal Hinge run, for every pair of arrivals in 128–256 separated by 16, the cosine between the two contrast vectors is at most −0.967. For every pair separated by 32 it is at least 0.946. The reader checks the signs and compares squared integers, without a floating-point threshold decision. A fixed label would leave a constant pattern. The other rule preserves the local parity signature on each side too, yet it loses the identification in most late comparisons.

## 2b · What the duration means

The clock is the number of complete incoming triplets at each named home. The comparison pools their books using the known sender and ordinal. No claim is made about the time needed to exchange those books. Link distance only specifies which receivers contribute.

The [proof](RETENTION.md#one-release-with-three-comparison-regions) gives $\|z\|^2/6>0.101$ in the larger twelve-link region through ten million, with the two reference regions enlarged too. On the original four-link region it guarantees a nonzero second difference that cancels constant and alternating components in every complete five-triplet window. That proof does not guarantee the three-way classifier for ten million arrivals. The count is a mathematical consequence of the step, beyond the direct measurement window.

**Scope.** A persistent normal mode of the pentagonal geometry is a competing interpretation. The data establish a localized response after support is removed on this fixed screen. They do not show an independently movable body in an otherwise uniform region. The signed questions are absent from this free evolution.

From the repository root, run the following with assertions enabled. The first command recomputes the integer packet hashes and counts. The second checks the long-window inequalities.

~~~sh
python -B -m model.candidate_laws.hinge.three_regions
python -B -m model.candidate_laws.hinge.retention
~~~
