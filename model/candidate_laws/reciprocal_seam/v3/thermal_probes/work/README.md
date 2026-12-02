# Can observer 10 use its surviving load difference?

Observer 10 on Level 13 witnessed **both an early repair and the later contrast**. Its own mutually confirmed contacts occurred in the following local order. The dependency ranks order these comparisons without providing elapsed time. [Original input digests and reconstructed contacts](results.json)

| Local dependency rank | Other observer | Own reading | Other reading | Native result |
|---:|---:|---:|---:|---|
| 33 | 11 | double | vacant | Both became single |
| 34 | 57 | single | double | Both readings retained |
| 35 | 13 | single | vacant | Both readings retained |

The final vacancy at 13 and double at 57 cannot undergo another native primary repair through 10. Each originally served link has a single at its middle endpoint, and the registered operation only converts a directly enrolled vacancy–double pair. We rechecked all 6,782 internal enrolled links in the Level 13 radius-64 sample and all 8,067 around the Level 202 safe-zone centre. None had a terminal complementary pair. The 48-byte material record contains no work-storage reading. [Native comparison](../../../coupled/coupled_run.cpp#L132) · [Original terminal census](https://floatingpragma.ai/experiments/reciprocal-seam.html#thermal-history)

## A reversible work probe with an independent receiving load

The added instrument has a weight and a separate two-level work load. We initialize the weight with one gap of working capital and the work load in its ground level. A forward stroke on oriented input (vacancy, double) exchanges it with (single, single). The inverse orientation is determined by the retained contact receipt. When probing through a middle station, exchange the vacancy station with the middle, run the same pair stroke on the adjacent double, and undo the first exchange. All three strokes preserve total load. At the end, the middle station again reads single.

We tested two local energy assignments on exactly the same registered inputs. Both give **one gap** on observer 10’s early repair and drive the separate work load to its excited level. This fixes the common dimensionless reference for the comparison. It is a conditional calibration in the replay. The archive has the two sharp endpoint records and their contact decision, with no native calorimeter or weight coupled to them.

* **On-site energy.** Each vacancy or double carries half a gap and each single carries zero. The first exchange costs zero. Relaxing the adjacent vacancy and double supplies one gap.
* **Enrolled-bond energy.** Each enrolled link currently joining a vacancy to a double carries half a gap. The early 10–11 repair eliminated two such links, to 11 and to 13. A relay of the surviving vacancy creates a new complementary link first. This costs half a gap at 10. The following repair returns it. At the Level 202 witness the middle has two enrolled double neighbours, so the same exchange costs one gap and returns one gap. The calculation includes every enrolled bond incident on each participant, including links leaving the three-station path. [Replay and receiver controls](work_probe.py)

| Tested input | On-site net weight gain | Enrolled-bond net weight gain | Separate one-gap work load |
|---|---:|---:|---|
| Early 11 vacant, 10 double | 1 | 1 | Excited for both |
| Held-out early 613 vacant, 634 double | 1 | ½ | Excited for on-site energy only |
| Terminal 13 vacant, 10 single, 57 double | 1 | 0 | Excited for on-site energy only |
| Level 202 terminal 1597149488 vacant, 1597149464 single, 1597152292 double | 1 | 0 | Excited for on-site energy only |
| Same terminal records, instrument disconnected | 0 | 0 | Remained in ground level |

The Level 202 numbers are registered native address offsets. All selected observers, the partners on their enrolled contacts and the fixed neighbours for the energy comparisons have certified core rows. Terminal refers to their completed primary contacts. The central origin journal is certified only through version 3,000. Each storage pointer was read in the executable instrument replay. None is an additional measurement made during the archived v3 run.

## Controls and coverage

For each model the weight changes by the energy difference across a stroke. It has nine levels spaced by half a gap. The experiment implements the stroke as a transposition on the joint material–weight basis, fixing a reading if the required destination weight is unavailable. We tested every elementary stroke at the named reference and terminal witness on all two- or three-site load inputs and all nine initial weight levels. This gave 1,134 exact reversibility, load and energy checks on each carrier. Every sample trajectory also recovered the input and initial weight on running the strokes backward. The second load can receive one spare gap only while preserving the initial working capital. Its transfer is reversible and separately conserves energy. With an empty initial weight, the on-site model still completes the terminal transfer. The bond model cannot pay for the initial relay and the three original readings persist. [Stored readout sequences and empty-weight control](results.json)

We repeated the conditional probe independently on all 237 terminal vacancy–single–double paths in the Level 13 sample and 277 in the Level 202 sample. Every path yielded one spare gap under on-site energy and zero under bond energy. To avoid counting the same stock repeatedly, we also computed the maximum number of paths with disjoint stations. A unit-capacity flow joins source, vacancy, middle, double and sink, with one capacity-one edge through each split middle. Each integral path realizes an allowed triple and each packing supplies a feasible flow. The exact single-round packing sizes are **166** and **198**. This bounds simultaneous use in the stated disjoint-path instrument. Future rounds, new stocks and exterior routes have separate eligibility.

A simpler discriminating measurement is available on a **single native repair**. After an independent calibration at 10–11, couple that same actual work reference to the held-out 613–634 repair. The models predict one gap and half a gap, respectively. Across 223 early repairs on Level 13, the bond assignment predicts half a gap in 173, one gap in 47 and one and a half gaps in three. The corresponding counts across 249 Level 202 repairs are 189, 53 and seven. The on-site assignment gives one gap for every early repair. Both assignments decrease on each native strict repair and preserve the same sharp contact records. Thus the specified early calibration alone cannot identify available work in the later records. A physical weight/energy coupling independently selected by the observer interface, or a finite implication identifying one of these energy differences from an existing measurement, would decide the test. This is a conclusion about the recorded sharp-load interface and the two specified completions.

**One measured ratio would predict a second.** Consider energies of the form $a$ times the number of vacant or double loads plus $b$ times the number of complementary enrolled bonds. The measured reductions in those two counts are (2, 2) for the early reference, (2, 1) for the held-out direct repair and (2, 0) for the proposed terminal transfer. The third vector equals twice the second minus the first. For **every** energy in this class and nonzero reference gap, the terminal work ratio therefore equals twice the held-out ratio minus one. With nonnegative coefficients the held-out ratio lies between ½ and 1. An independent result outside that interval excludes the nonnegative family. This identity uses actual neighbouring receipts and is checked on both carriers. It predicts the work of the added reversible route when its energy and work interface satisfy the stated conditions. [Measured reduction vectors](results.json)

## Replay

From the public RER checkout with this experimental package, use Python 3.11+, NumPy and SciPy. Supply the Level 13 material manifest and its shards 00000, 00064, 00128, 00192 and 00256, and the Level 202 radius-3,000 material directory. The decoder verifies the original hashes, the reciprocal copies and the local sequence including the terminal booking. [Public input register](https://floatingpragma.ai/experiments/lss202-files.html)

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.v3.thermal_probes.work.work_probe --level13-shards LEVEL13_RELEASE/records --level13-manifest LEVEL13_RELEASE/manifest.json --level202-material LEVEL202_MATERIAL --verify
~~~
