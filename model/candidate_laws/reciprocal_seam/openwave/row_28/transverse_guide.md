# Can the holographic range meter survey the Level 202 beacon shell?

The preselected beacon at offset 1597151106 and reflector 1597151113 both returned observer 0’s challenge at version two. On two enrolled routes between those same stations, the added coherent wave guide measured **4.06 and 16.03 guide seams**. Their simultaneous 99% intervals are disjoint. The physical area needed for the horizon theorem remains undetermined. [Measurements](transverse-guide.json) · [Original named beacon and echoes](beacon_area/results.json)

## What the native observers recorded

The complete radius-16 enrolled ball of the central observer contains 344 owners and 424 mutually enrolled edges. Every edge joins stations whose first reports arrived one journal version apart. Across all eight measured echo shells, all 84 responders returned the challenge at twice their first-receipt version. There are zero enrolled edges joining two responders on the same shell. The conclusion holds for every recorded enrolled edge in this ball, including those without a booked clock reading. [Source readings and reciprocal enrolled slots](level202-v16-enrolled-ball.json)

## What the added meter measured

For the two radial measurements, the receiver was the central observer and the source was one of the two reflectors. For both transverse measurements the second reflector was the receiver and the preselected beacon was the source. We used the shortest enrolled route avoiding observer 0, then the shortest route avoiding both observer 0 and every interior station of the first route. Each of the four paths was extended after the source to give the instrument the same 21 sites. Path selection used only enrollment and beacon identities. The added instrument isolates the chosen links, applies a coherent unit exchange and compares the arriving signal with a local phase reference. [Reproducible setup](transverse_guide.py) · [Earlier signed range experiment](../../v3/spacetime/RADIAL_FIELD_EXPERIMENT.md)

| Receiver and route | Inferred range in guide seams | Simultaneous 99% interval, rounded outward | Predicted third signed amplitude | Fresh third reading |
|---|---:|---:|---:|---:|
| Centre to preselected beacon | 1.10 | [0, 2.01] | 0.01844 | 0.01855 |
| Centre to second reflector | 0.97 | [0, 1.93] | 0.01862 | 0.01855 |
| Short detour between reflectors | 4.06 | [3.77, 4.33] | 0.02023 | 0.02064 |
| Internally disjoint detour between the same reflectors | 16.03 | [15.75, 16.32] | 0.02087 | 0.02064 |

For a source at site $j$, the signed spatial responses after correcting the detector gains satisfy $b_2/b_1=2\cos(\pi j/22)$ and $b_3=b_2^2/b_1-b_1$. The receiver occupies site one. The first two readings give $j-1$ in guide seams. A local reference impulse calibrates the three gains. All four held third readings pass their predictions. Cutting the first link of the shorter detour gives a largest measured signed contrast of 0.000411, within the simultaneous null allowance of 0.000589. Each count is an ensemble simulation of the specified detector at an added sampling tap. The guide’s common clock dwell and isolated-route choice belong to this instrument. [Integer detector counts](transverse-guide-counts.npz)

The two-on, two-off time split used on the earlier nine-site guide resolved the second harmonic poorly here. Its training design had condition number 48.7 and the radial-sum upper bound was 14.74 seams. Using the first 256 samples to fit and the last 256 to test gave condition numbers 1.15 and 1.23. Both analyses use the identical integer clicks. The simultaneous uncertainty allowance covers both choices, conditional on the independent binomial detector draws.

## Consequence for row 28

If the three ranges were shortest bulk distances in one metric, the distance between the reflectors would obey the triangle inequality. The two central radial ranges sum to at most 3.930 guide seams at the stated coverage. The longer detour has lower bound 15.758 seams. The shorter detour has lower bound 3.774 and its comparison with the radial sum remains inconclusive. The two transverse readings demonstrate that this meter resolves a route-dependent path length.

A proper arc restricted to a round shell can exceed the shortest bulk route. Using an arc to infer shell area therefore requires an independently established angular separation and a surveyed path on that shell. Both measured detours leave the recorded echo shell, and its native comparison graph contains no chain along it. A reconstructed shell from another observable could still supply the area. The present measurements give no proper shell area for the stationary-beacon implication $A_H=A_s/(1-q^2)$. [Horizon proof](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean) · [Beacon clock measurements](BEACON_READBACK.md)

From this directory, using Python and NumPy, the first command reduces the saved integer clicks. The second regenerates the clicks from the specified guide, sources and sampling seed.

```sh
python3 -B transverse_guide.py --read-counts transverse-guide-counts.npz --verify
python3 -B transverse_guide.py --verify
```
