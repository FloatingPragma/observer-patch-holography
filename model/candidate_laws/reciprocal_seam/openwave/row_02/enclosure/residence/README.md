# Can the split make a load miss a tick?

**A real one-pulse difference appears in the terminal clock counts. A one-record difference also appears between two catalogue seals. Neither gives a different residence time in a coherent return on the tested schedule.**

[Measured counts and controls](readings.json) · [Replay](measure.py) · [Checks](test_residence.py) · [Finite proof](Residence.lean)

## Who holds the clocks?

Use release `20261203-electric-seams-v1`, run `level202-r7904`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Prefix each address below with 155377. In the [sharp opening](../star/README.md) A = 7120 goes from double to lower, H = 6928 from vacancy to upper. Their charges stay −3 and 0 in thirds. The shared service has dependency depth 17. It is A's first and H's second enrolled service. Depth orders the writes. Every ordinary split amplitude transfers one load from A to H, so even a different choice of times for that one service multiplies all its branches by the same load phase.

The [terminal records](../../../../coupled/row_schema.json) on the [ten-owner apparatus](../pair/README.md) have three acquired hands. A is the passive formed partner. Its 65535 exposure words mean missing. Its partner reading matches H's recorded pair bits, and 6931 copies H's return. The sharp idle exchange and the hand and material readings use separate cohorts.

| Owner | Chart | Trial | Raw and corrected exposures in π/6 | Hand bits as an integer |
|---|---:|---:|---:|---:|
| 7040 | 30 | 17 | 97, 181 | 2 |
| H | 30 | 140 | 98, 182 | 6 |
| 7052 | 30 | 130 | 98, 182 | 0 |

The [hand](../../../../coupled/coupled_run.cpp#L226-L245) is a held spatial comparison. Its two modes have gap (5−√5)/2. Local staging parks this hand. An odd single-port trial adds one exposure, the other two trials add two. The inverse chart adds 84 on fresh corrected copies. These are programmed pulse counts.

Check every acquired source of the same chart, payload class and exposures in authenticated block 1486. The four columns keep all port-zero clicks for raw cosine, raw sine, corrected cosine and corrected sine. Each has the stated denominator.

| Stock and exposures | Per axis | Cos | Sin | Corrected cos | Corrected sin | Raw cos interval |
|---|---:|---:|---:|---:|---:|---:|
| Held, 97 and 181 | 318 | 87 | 90 | 68 | 28 | 0.1948–0.3636 |
| Held, 98 and 182 | 3483 | 431 | 1058 | 1082 | 420 | 0.1058–0.1434 |
| Formed, 98 and 182 | 356 | 40 | 119 | 113 | 60 | 0.0638–0.1782 |

The raw cosine separates 97 from both 98 cohorts. All twelve Clopper–Pearson intervals contain the common calibrated rates 1/6 + (cos θ or sin θ)/(4√3), θ = gap × exposure. Coverage is at least 99% jointly for these twelve settings by Bonferroni under the simulator's independent draws. The contacts were selected for their charge records. This compares pulse lengths and tests the common rate. No hand was sampled at both ends of the split across their journal updates.

## What an unequal halt would do

Take fresh **closed** copies of the ten-owner and eleven-owner apertures. Run [ordinary catalogue repair](../../../../engine.py) with both asynchronous orders and the distance compiler. Relay slots are locally renumbered. The distances, hence seal times, are independent of tie breaking. The home record is zero. The last empty comparison seals A and H at (5, 6) on ten owners and (4, 5) on eleven. These are clocks on the bounded copies. The open Level 202 network has other contacts.

Suppose a price per load acts on each local record. On a pair held as (2,0) the accumulated load count would be 2a. The (1,1) alternative gives a+h. The separate seals would leave a difference of one. A halted journal produces no further read. A joint return under [c3 and c6](../../../../SPEC.md#declared-construction) compares equal counts. Continuing A through the matching count restores zero difference. A seal supplies no operation that reunites the alternatives while freezing a stock's phase.

More generally let nᵢ be each owner's count and Nᵢ its held load. Between transfers the sum of Nᵢ times that owner's count increment equals the change of Σ nᵢNᵢ. At a load-changing event with common reading t, the extra change is t Σ ΔNᵢ = 0. [The theorem `history`](Residence.lean) sums this identity even with different final counts and independent halts. Consequently any two histories with the same initial and final weighted loads give equal exposure. Apply it separately to each complete outcome including references and controllers, before adding amplitudes. A change of order or field covariance can change the interference but cannot expose the common factor. The theorem requires matching counts at every branch-dependent transfer of load. It applies to the equal-count return protocol. It does not assign physical durations to the primary conflict graph.

## Can the detector tell the difference?

On fresh replicas **after** ordinary service use the [three-contact echo](../../coherent_reference/split/README.md) with the verified signed strict column. The intact and unshifted split have equal charges at both sites. Keep the collar private. As a sensitivity control insert a phase of 1/36 radian per unmatched load count. This coupling and a reunion at unmatched counts are supplied.

| Comparison | Positive setting | Negative setting |
|---|---:|---:|
| Matched records | 0.433013 | 0.433013 |
| One extra count at H | 0.425902 | 0.439789 |
| One extra count at A | 0.439789 | 0.425902 |
| Extra at H, blank disclosed | 0 | 0 |

The scores differ at absolute precision 0.001. Trying to use the terminal grant itself as the timing switch would disclose the alternative. An intact H is vacant, hence ineligible under the [grant rule](../../../../coupled/coupled_run.cpp#L206-L218). The last control copies this distinction. A calibrated coupling to an independently resolved unequal duration with a coherent return remains open.

From RER with the adjacent Collider and [mounted archive](../../../../RUNS.md#local-data-and-collider), run

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_02.enclosure.residence
python3 -B -W error -m "$m.measure" ../large-defect-collider --verify
python3 -B -W error -m pytest -q -p no:cacheprovider --pyargs "$m.test_residence"
cd Lean
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/reciprocal_seam/openwave/row_02/enclosure/residence/Residence.lean
~~~
