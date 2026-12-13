# What changes when the primary covers the complete sphere?

**A receiver's arrival history can change while the local release predictions agree.** On Levels 8, 10 and 13 the same eight triples of low native labels pass the local comparison. The first reports from some of them enter observer 0 through different suppliers or on different records. A second selection includes reports received close to the seal of each journal.

[Archive extraction](complete.py) · [Primary records](complete.json) · [Local replays](complete_clock.py) · [Detector readings](complete_clock.json) · [Independent check](complete_test.py)

## Observer 0's journal

All native owners report on these complete primary spheres. Each has several connected components. Observer 0 receives the initial loads of the origins in its component, beginning with its own home record at version zero. The seal follows its last productive record. The two right columns give the first and last observed versions among the selected home reports in each region.

| Level | Owners | Components | Origins at observer 0 | Seal | Low keys | Keys from deepest origin |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 1,310,720 | 2,844 | 1,307,271 | 1,536 | 25–533 | 1,291–1,363 |
| 10 | 20,971,520 | 44,864 | 20,916,303 | 6,144 | 25–537 | 5,892–6,069 |
| 13 | 1,342,177,280 | 2,877,176 | 1,338,637,098 | 49,152 | 25–537 | 48,912–49,122 |

Read two intervals of 65,536 native keys per level. Begin at zero and at the origin of the last productive report named in the receipt. Within each interval take the first eight disjoint triples in ascending A order satisfying the [same local checks](follow.md#three-holders-with-two-reciprocal-receipts) and having all three home loads in the journal. A and H report a strict opening and A and B a quiet comparison. B was vacant and remained so at primary settlement. The comparison on a separate booked cohort gave +3 at A and −3 at B in 25 cases and zero at both in 23. Its inverse gave zero in all 48. The journal identifies **initial** loads. The local records supply the strict opening, signs and booking.

Each arrival in the primary JSON lists version, receiver slot and initial load, in A,H,B order for the three entries. For example, A,H,B = 16528,16608,16531 sent loads 0,2,0. On Level 8 they reached observer 0 at 532,533,531 via slot 2. On Level 10 they reached it at 536,537,535 via slot 2. On Level 13 the versions matched Level 10 and the slot was 0. The two contacts have the same relative order in all three runs. A second triple 3361,3372,3363 has identical local source digests across levels, with the same slot change. Equal numerical labels compare preparations in separate runs. They confer no identity across levels.

On Level 13 the reports from 872415300,872416008,872415303 arrived at 49,121,49,120,49,122 via slot 0 with loads 0,2,0. This leaves thirty more records through observer 0's seal. No archive here pairs observer 0's updates with elapsed clock samples. A version dates arrival in that journal only.

## A fresh release on each preparation

Apply the [three-holder protocol](follow.md#the-v4-comparison) to the sharp signs and vacancy at A,H,B. Supply the release, isolated contacts with fixed exterior, aligned continuing records including waits, and the two choices of initial gate reading 0 and −1. Start the forming link from the recorded strict change relative to zero. Alternate visits in the observed priority order. An independent copy ends at each requested count. No intermediate observation is made on that copy. A separate control leaves distinguishable records of every intermediate word.

The [two-lag comparison](long.md#a-coincidence-test) uses two independent terminal copies at even counts t and t+d in one window. Subtract the chance of two negative reports at B when independently shuffling the two lists of stop counts. This preserves their individual means. Call the difference D(d). Use the same decision rule throughout. Decline if |D(2)| < .003 or D(8) > −.006. Otherwise a negative D(2) predicts +3 at A on the separate booking and a positive D(2) predicts zero.

For **every** triple take all four successive windows of even local counts ending at 1,536, 6,144, 13,952 and 49,152, starting at count two. They are comparison lengths chosen to include the numerical seals and the longer Level 202 follow-up. Only A,H,B are propagated. The archive establishes neither automatic release nor a conversion from these counts to journal versions.

Two Level 13 examples use the zero gate setting and A–H first, over counts 13,954 to 49,152.

| Receiver B | Two negatives two counts apart | Shuffled | D(2) | D(8) | Booked at A |
|---:|---:|---:|---:|---:|---:|
| 872415303 | .138765 | .116939 | +.021826 | −.031251 | 0 |
| 872428139 | .065093 | .075800 | −.010707 | −.024047 | +3 |

All 48 triples agree with the booked comparison in all windows and both settings. Every marked control declines. There are only twelve distinct local histories, including the two gate settings. The archive signs initialize the copies, so agreement is conditional on that preparation. This sample gives no estimate of prevalence and no history of spontaneous motion across a whole sphere.

The [independent fixed-point calculation](long.md#check-the-long-propagation) covers all sixteen combinations, including four absent here. At 49,152 visits the vector error bound 32n/2⁶⁰ is below 1.4 × 10⁻¹². Across the four windows D(2) is below −.005 for a lower released at A and above .0117 for an upper. D(8) is below −.012 for either. The copied control gives |D(2)| below .000039 and |D(8)| below .000001. Errors below .001 per coincidence probability preserve the decision on this domain.

## Replay

Release `20261203-electric-seams-v1`, seed `2026120113`, shot zero. Each entry in [complete.json](complete.json) includes its pinned run manifest SHA-256 and compressed journal SHA-256. The archive reader verifies both digests and the observer and electric summary files. It streams journal blocks through the requested origins and fingerprints the five material arrays over each selected interval only. The per-case digest uses the [seven-column order](follow.py) with implicit native keys and a constant reporting flag. The complete material arrays are neither copied nor rehashed in full.

From the research repository the first two commands after setup work offline. The third exports every local count. The last checks the primary records against the mounted release, with an optional `--archive` path to the observations directory.

~~~sh
export OPENBLAS_NUM_THREADS=1
module=model.candidate_laws.reciprocal_seam_v4.openwave.slice202
dir=model/candidate_laws/reciprocal_seam_v4/openwave/slice202
.venv/bin/python -B -m "$module.complete_clock"
.venv/bin/python -B -m pytest -p no:cacheprovider -q -W error -o consider_namespace_packages=true "$dir/complete_test.py"
.venv/bin/python -B -m "$module.complete_clock" --traces /tmp/complete_clock.npz
.venv/bin/python -B -m "$module.complete"
~~~
