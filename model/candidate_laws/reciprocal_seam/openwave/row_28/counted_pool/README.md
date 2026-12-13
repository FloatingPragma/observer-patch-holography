# Can a receiver fill the proposed horizon budget by keeping both exposure counts?

The [extra reads](../simpler_route/enclosure/extra/README.md) exclude the specified complete encoding with four reads and signs set in advance, or with two reads even when all birth signs can be chosen. Four reads with freely chosen signs and unrestricted nominations remain undecided.

The [two-copy capacity bound](../simpler_route/enclosure/README.md) excludes one proposed carrier of the entire horizon once the signs precede the selected message. A separate physical area comparison and a full encoding are open.

A receiver pools every strict sign, material comparison, clock click **and both exact counts** from one terminal acquisition. Give the senders control over every sign and trial. Even with 99% success instead of perfect readback, on the fresh-load branch below the log number of messages per owner is at most **0.406340 nats**. If proposals are fixed independently of fresh loads, the ceiling is **0.335455**. Both fall below the nominated **0.40774206035**.

The bottleneck is physical competition. Some potential pairs share the only owner that can repair either of them. One must lose. A second loss arises because a family selects its proposed sender before checking which loads can use that route. A rejected proposal leaves the family silent. Neither effect needs a global clock.

[Design and follow-up](DESIGN.md) · [Receipt](counted.json) · [Detector and grant audit](counted.py) · [Finite inequalities](Counted.lean) · [Controls](test_counted.py) · [Terminal comparison](../terminal_capacity/README.md)

## Which observers and messages?

Take the [registered sibling comparison](../../../coupled/coupled_run.cpp#L128-L285) and [electric sign readout](../../../coupled/electric_run.cpp#L113). The partners compare their sharp signs. The sibling sender, receiver and original partner where applicable report all terminal results to one reader. Allow perfect pooling. This is an upper bound even if gathering those reports would take longer than the observer has.

* Fix the Level 202 graph, with N = 20 × 4²⁰² owners. Use the [fresh preparation](../late_query/README.md) with independent initial loads 0, 1, 2 of probabilities (1,5,1)/7, except at up to 91,149,111 predetermined sites with arbitrary fixed loads. For the first bound allow any mutual offers and priorities, even selected after the loads. For the second fix them independently of the remaining loads. Use a strict order, including any tie resolution.
* Freeze the preparation, charges on held stocks, accepted repairs, route identities, charts and other primary data **before** choosing a message. Permit one free bit per strict pair even though the actual sign is random. Let every granted sender freely choose one of 157 trials. No message goes into a command label, seed, enrollment, additional charge, stopping rule or future consultation. A decoder may know the entire frozen preparation.
* Use [fresh matched cohorts](../terminal_capacity/README.md#what-observers-can-compare) with the conditional table probabilities and independent innovations for the signs, hands and two material arms. The comparison gives the decoder each analyzer label. In the stronger instrument the reader can choose a common setting for the two arms at a grant, even after learning the counts and previous results. A setting cannot carry a sender's further message. The two-copy control repeats each **same** chosen trial on fresh cohorts. One pair of counts identifies the trial's exposure class on every copy.

These are finite probability models for the comparison. A fixed pseudorandom seed establishes neither the load independence nor the joint detector calibration. A whole-sphere mathematical bound on this branch uses the local rules and no extrapolated cut frequency.

## Counting the messages

Write k for strict births, g for grants and f for grants from formed stocks. Each strict birth changes an original 0 and 2 into singles irrevocably. The births are a matching of the initial opposite edges. Only the lower end can send, so f ≤ k. One reservation per four siblings gives g ≤ N/4.

**Competing pairs.** On the simple three-neighbour graph, include every physical edge, even if rejected. Let U count sites with an opposite extreme neighbour. At each centre fix two of its three neighbours before drawing loads. Count the centre in J if both designated neighbours have that centre as their only opposite. At least one of them must be unused, and no other such centre can claim it. Hence **2k ≤ U − J**. This last subtraction is [checked in Lean](Counted.lean) and tested against maximum matching on all 6,561 load assignments of an eight-vertex cube.

Under entirely independent loads,

    E U / N = p = (2/7) [1 − (6/7)³] = 254/2401,
    E J / N ≥ j = (2/7³)(6/7)⁴ = 2592/823543.

The centre and two neighbours cost 2/7³. At most four further sites have to avoid the centre's load. Shared sites or adjacency between the designated neighbours can only reduce the cost. One changed load affects at most four U indicators and ten J indicators within distance two. The change of (U − J)/2 is at most seven.

**Proposal winners.** If the nominee set W is fixed before the fresh draws, |W| ≤ N/4. Every held sender is an initial single in W. Every formed sender belongs to W and contributes to U. Their two candidate counts have means at most 5N/28 and pN/4, and changes at most one and four.

With ε = 0.0001 the supplied sites cost at most 7 × 91,149,111 < εN/2 by coupling to a fully fresh word. For each count, bounded differences give an upper tail at most exp(−2(εN/2)²/(49N)) < exp(−402). Thus jointly, with failure probability below exp(−400) over preparations,

    k/N ≤ (p−j)/2 + ε < 0.051421,
    (g−f)/N ≤ 5/28 + ε,    f/N ≤ p/4 + ε     [independent nominees only].

The first bound holds simultaneously for every matching on that load word. This probability concerns the preparation, separately from the following decoding error.

**A grant with exact counts.** For chart length L the two exposures are 12(1+L)+c and 12(1+2L)+c, with c in {0,1,2,11}. They carry a single label. Once c is known, all four hand clicks can be generated locally. For held stock the two material bits are the informative outputs. For formed stock they are the two agreement bits, since the first signs are fresh and fair. A route away from the formation seam can be simulated by erasing certain correlations with independent fair signs. The detector bound gives the reader the more informative version.

For each chart, class and setting let P be the four-outcome probability for a trial. Use a positive reference q of total mass at most one, common to the trials of this class at that setting. Bound the moment

    A = Σᵧ P(y) [P(y)/q(y)]^(1/4).

The script checks all 120 charts × 157 trials and all 24 held or 9 formed settings. For D = 2³² it uses q = b/D, with b = 1 + floor((D−8) times the class mean probability) per outcome and verifies Σb ≤ D. This defines a reference directly. For the numerator it uses a = 2 + floor(D times the computed probability). The extra quantum after rounding exceeds binary64 error in a half-sum, complements and one product on [0,1]. Each term is bounded by a z/D² with integer z satisfying z⁴ b ≥ D⁴ a. The fourth roots and all later upper bounds use integer or rational arithmetic.

Let u_c bound A for every trial with count label c. For a uniform analyzer average over its settings before maximizing over trials. For a reader-selected analyzer take the largest setting as well. For r copies, successive conditioning bounds the moment by u_cʳ. Give the reference label c weight u_c^(4r)/B, where B = Σ_c u_c^(4r). Including the exact label now costs at most B^(1/4) in the moment. The reference weights depend on the chart and the protocol, never on the hidden trial. The largest B across charts is bounded as follows.

| Setting, copies | Held H | Formed F | Any proposals | Independent nominees | Reporting cut |
|---|---:|---:|---:|---:|---:|
| Uniform, 1 | 4.0152212 | 4.2142246 | 0.385653 | 0.322200 | 0.283401 |
| Reader, 1 | 4.1533303 | 5.5298577 | 0.406340 | 0.335455 | 0.299931 |
| Uniform, 2 | 4.0305237 | 4.4473383 | 0.389177 | 0.324309 | 0.286281 |
| Reader, 2 | 4.3165614 | 8.1293572 | 0.433808 | 0.352572 | 0.322088 |

The last three columns are **upper bounds** in nats per owner. The [finite likelihood and extension inequalities](../terminal_capacity/Terminal.lean) with success s ≥ 0.99 for every one of M messages yield

    M (s/2)⁵ ≤ 2ᵏ H^(g−f) F^f.

Indeed the joint moment is at most the fourth root of the right side. Discard the likelihood tail above (twice that moment bound divided by s)⁴. Each message retains success at least s/2 and the reference has mass at most one. The conditional bounds multiply even when a reader uses prior outcomes. For arbitrary proposals substitute g ≤ N/4 and f ≤ k since F ≥ H. For independent nominees use the two tighter counts. The positive series for the logs includes a rational upper tail.

Even rounding H and F up to 4.16 and 5.54 in the reader's one-copy test gives less than 0.40676. Omitting J at those rounded values leaves the ceiling above 0.40819 even before allowing for fluctuations. Alternatively, with independent nominees and a uniform setting, simply multiplying the [earlier factor](../terminal_capacity/README.md) 1.24 by four to retain the exact label already gives 0.364281. The two-copy arbitrary-proposal ceiling is inconclusive.

## Checks on the records and alternatives

Release `20261203-electric-seams-v1`. The Level 202 radius-7,904 manifest SHA-256 is `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. The complete sphere index SHA-256 is `dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a`. The program checks the kernels, table, census, four archives and primary row hashes. It reconstructs successful sources from the two enrollment masks, ballots, loads and pairing records before comparing grant flags and exposure pairs.

| Complete level | Owners | U | J | Births | Nominees | Grants | Held grants |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 80 | 9 | 1 | 3 | 20 | 14 | 13 |
| 2 | 320 | 47 | 2 | 20 | 80 | 55 | 49 |
| 3 | 1,280 | 151 | 5 | 61 | 319 | 223 | 207 |
| 4 | 5,120 | 532 | 19 | 218 | 1,279 | 905 | 855 |

The reporting cut uses its own 93,721,681 owners, 16,915,901 grants and an allowance for **all** 4,107,926 strict births including halo births. This column needs no independent load distribution. It still needs the specified fresh detector. None of these rates is an estimate of how accurately anyone read an unknown message in the archive.

* Counts alone can send four labels per grant without error using trials 0, 1, 25 and 2. For a preparation control on the complete Level 1 graph, enroll only siblings 0 and 3 in each family, with 0 ranked higher. Every such pair has valid physical frames. With all singles the count code gives log(4)/4 nats per owner. Give siblings 0 and 3 loads 0 and 2 instead. Each pair forms, its lower end can send and its partner is the receiver. With the **gifted free sign** the count code now gives log(8)/4 > 0.5198. This tests the idealized preparation and selectable-sign assumptions. No seed realizing those choices is claimed.
* Copying a trial command on the reporting cut would give more than 0.91 nats per owner. A [repeated comparison without a command copy](../terminal_capacity/README.md#controls-that-exceed-the-proposed-rate) can also exceed the proposed density. Persistent addressed histories and [new charge queries](../charge_routes/GEOMETRY.md) are further distinct instruments.

## What this decides about the static route

The [public carrier theorem](../../../../../../paper/tex_fragments/PUBLIC_RECORD_CAPACITY.tex#L172-L204) gives log M ≤ log D for a carrier of dimension D. A small M on one readout is compatible with a larger carrier. This result excludes **saturation by this pooled comparison** under the stated preparation and detector. It leaves the physical carrier size and its attachment to the observed horizon open.

If one separately identified the attainable message density σ itself with the horizon entropy per owner, the [same-horizon implication](../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean) and [nominal unit conversion](../quantum_words/Window.lean) give HΛ² σ > 1245.443 for a positive vacuum rate in km/s/Mpc. The one-copy ceilings would require **HΛ > 55.36** or, with independent nominees, **HΛ > 60.93**, incompatible with the [nominated 55.26745](../fixed_capacity/README.md) on that identification. These are conditional tests at the stated units. No horizon, absolute area or measured expansion follows from the grant records alone.

## Replay

From the research repository root with NumPy and the repository Lean environment, use the tracked inputs only.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_28.counted_pool
d=model/candidate_laws/reciprocal_seam/openwave/row_28/counted_pool
python3 -B -m "$m.counted" | diff - "$d/counted.json"
python3 -B -m unittest "$m.test_counted"
(cd Lean && lake env lean -DwarningAsError=true -j1 "../$d/Counted.lean")
~~~

Lean checks the lost-leaf injection, label inequality, rounded rate comparison and conditional rate floor. The probability model, combinatorial expectations, concentration argument, table enclosure and horizon premise remain explicit inputs to those proofs.
