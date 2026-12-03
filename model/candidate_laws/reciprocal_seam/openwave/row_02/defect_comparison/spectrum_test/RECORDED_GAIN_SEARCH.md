# Can the gateway records predict three charged-lepton masses?

The collider figures on this page use the commissioned source at the archived revision. Reproducing them requires the original LDC fixtures, pulse settings and detectors. The electric release requires new receiver records on its flux-carrying seams. [Current preparation and readout](../../../../coupled/ELECTRIC_READERS.md)

The closest source-only reconstruction gives 105.66 MeV for the muon used in calibration and **1,643.50 MeV for the held-out tau**, 7.51% below 1,776.93 MeV. On the Level 202 slice, the same calibration gives both ratios within a factor of 1.10 at both ends of 90 of 7,086 tagged transfers. Within a factor of 1.02, the count is zero. The measured pairing produced 90 matches where rearranging recipients among comparable sources gives an expected 91.75. This experiment supplies no evidence that a particular transferred excitation carries the reconstructed hierarchy.

## What the observers recorded

Each footprint has a canonical third-station receipt on the lower weak branch and no upper-branch receipt. The collider archive supplies three local comparison ranks and three primary decision bytes for each eligible endpoint. Each rank and byte is independently checked against the opposite station at that seam after interchanging the two participants’ fields. All three gateways must have this corroboration and a registered material chart. The selection uses one footprint per tag, even when the trial table contains several mass hypotheses for that tag. Hypothetical MeV labels in the trial table never enter the readout.

| Coverage in compact lower-only footprints | Level 13 | Level 202 slice |
|---|---:|---:|
| Lower-only third-station tags | 891 | 12,253 |
| Complete source records | 784 | 10,661 |
| Complete receiving-station records | 597 | 8,161 |
| Both endpoints complete for the same tag | 527 | 7,086 |

These tags select an observed weak branch. Assigning their levels to electron, muon and tau is the hypothesis under test. The archive does not establish physical spin, a rest frame or three free particle poles for these tags.

## Exact obstruction for an individual gateway rule

Take the registered rank-three band with projected three-mouth Gram matrix \(G_{ii}=1/4\), \(G_{ij}=-\sqrt5/20\) in a representative chart. All six registered frames belong to the same orbit. If the positive local gains are \(w_1,w_2,w_3\), the proposed zero-baseline energy levels are the eigenvalues of \(D^{1/2}GD^{1/2}\), with \(D=\operatorname{diag}(w_1,w_2,w_3)\). Matching the trace, the sum of two-by-two principal minors and the determinant fixes the unordered gains for any specified triplet. With one common energy unit and the charged-lepton masses varied across their quoted error boxes, the required gain intervals are disjoint. Ordered gain ratios must obey

\[
71.183306 < w_2/w_1 < 71.183439, \qquad
13.153174 < w_3/w_2 < 13.154555, \qquad
936.28812 < w_3/w_1 < 936.38473.
\]

The widest measured within-station positive primitive ratio across these four samples is 56. The primitives are reciprocal rank, comparison age relative to the latest rank (implemented as \(1+r_{\max}-r_i\)), successive booking intervals, one plus either participant's load, one plus their absolute difference, and one plus the decision code. Reciprocals have the same maximum-to-minimum bound. At any station, every nonzero nonnegative weighted sum of these primitives, their reciprocals and a positive constant inherits that bound, because every term separately satisfies it. This whole family is incompatible with the required gain contrast on every covered tag.

Even an arbitrary nonlinear assignment of one gain to the complete local **rank and decision word** fails to give the three target masses at every selected endpoint in any of the four samples under a common energy scale. Represent each distinct rank/word as a vertex. Two vertices appearing at different mouths of the same station need different gain intervals. Four vertices on Level 13 sources are pairwise joined, namely \((1,4),(2,4),(3,4),(4,24)\), with each pair witnessed on a tagged record. They would need four different intervals. The receipt lists the six witnesses and the corresponding independent obstructions on Level 13 receivers and both Level 202 roles.

Allowing each station its own energy unit still excludes any single monotone function of rank applied universally. At Level 13, source 73,238 records ranks \(2,3,4\) and source 15,701 records \(1,2,3\). The same pair \((2,3)\) would have to realize both adjacent gain ratios. Reversing monotonicity exchanges the incompatible ratios. This test finds 69 such rank pairs at Level 13 sources, 140 at Level 13 receivers, 476 at Level 202 sources and 760 at Level 202 receivers. The obstruction is specific to this candidate band, zero baseline, the stated gain rules and a universal three-level reading. It allows richer joint observables, other operators and independently selected particle subfamilies.

## Held-out nonlinear search

At each endpoint, compute rank, age \(1+r_{\max}-r_i\), or successive intervals between ordered comparison ranks measured from zero. Use the raw values or their logarithms, then linearly rescale the three entries to the interval from zero to one at that station. A zero-span triple maps to three zeros. A seventh alternative uses the ordered positions \((0,1/2,1)\). For each of these seven choices test increasing and decreasing exponential gains. Each slope is fitted to the median Level 13 muon/electron ratio alone, within absolute slope 32. The global energy unit converts the corresponding median Level 13 lightest level to 0.51099895069 MeV. The tau mass enters only evaluation. Each endpoint role has a separate calibration, and an additional test transports exactly the *source* slope and energy unit to its matched recipient.

Among the 14 proposed models, 12 attain the training median at sources and 14 at recipients. Several source models tie for training accuracy at the reported precision. The training-only tie-break uses a fixed lexical ordering. Its source and receiver selections both give a held-out median tau reading of 9,251.81 MeV. The increasing logarithmic age model is the favorable alternative identified after looking at the tau. Its consistency can be checked independently across endpoint roles, tighter tolerances and comparison targets.

| Increasing log-age gain, one Level 13 source calibration | Level 13 | Level 202 slice |
|---|---:|---:|
| Source hits within factor 1.10, all eligible sources | 432 / 784 | 5,540 / 10,661 |
| Jointly covered tags with a source hit | 324 / 527 | 4,059 / 7,086 |
| Jointly covered tags with a recipient hit | 17 / 527 | 226 / 7,086 |
| Same tag hits at both ends within factor 1.10 | 8 / 527 | 90 / 7,086 |
| Same tag hits at both ends within factor 1.02 | 0 / 527 | 0 / 7,086 |
| Expected joint count on pairing at random within strata | 8.50 | 91.75 |

One reproducible Level 202 example is footprint 4,292,909,456. Source 1,430,969,818 recorded ranks 29, 30, 28. Its tagged recipient 1,430,969,819 recorded 32, 30, 31. Both produce the same estimated levels of 0.51100, 105.65838 and 1,643.49530 MeV under the proposed reading. Their primary decision bytes differ, and the age rule uses only the ranks.

Of the 4,059 paired-sample Level 202 source hits, 4,034 have three consecutive comparison ranks. An interval with this shape repeats the same normalized inputs. Under uniform reassignment of recipients within strata defined by compact footprint shape, both material charts and the source's seven-level ancestor, a stratum of size \(n\) with \(a,b\) endpoint hits contributes \(ab/n\) expected jointly. This checks the consequence of the actual pairing without treating duplicate rank patterns as independent discoveries. With all strata pooled, the expected counts are 10.45 and 129.46. Neither reference mean is a significance test.

Scanning all source models for a match to alternative tau targets gives equally high or higher Level 202 source-hit counts at 194 of 2,001 positions logarithmically spaced from 2 to 100 muon masses. This is a sensitivity calculation to the choice of target and readout rule. All fitted source alternatives have zero Level 202 joint-ratio hits within the quoted particle-data mass windows, even at the source alone. Each independently receiver-calibrated alternative already has zero Level 202 hits within a factor of 1.10 at those 8,161 endpoints. The distinct, nonzero paired counts in the table use the *source* calibration at both ends. [PDG charged-lepton benchmark](https://pdg.lbl.gov/2026/tables/rpp2026-sum-leptons.pdf)

## Independent compact clock comparison

The collider archive also contains three measured native instrument frequency gaps per material station, extracted from occupations of prepared compact modes. Three of these gaps allow a stronger test than a raw frequency ratio. Any affine map from the three mode levels to electron, muon and tau energies preserves the ratio of the whole frequency span to the electron–muon spacing. Reversing the sign of the calibration allows either adjacent gap in the denominator. Across all 114 measured line intervals at 38 Level 13 stations, the most generous whole-to-adjacent upper bound is **3.70374**. The charged-lepton mass box requires **at least 16.89370**. All 38 fail even with arbitrary additive energy and either calibration sign. These independently prepared compact clock trials share zero station IDs with the Level 13 lower-only source/recipient sample. Combining the comparisons does not identify common excitations.

## Replay

From the workspace root run

```sh
python3 reverse-engineering-reality/model/candidate_laws/reciprocal_seam/openwave/row_02/defect_comparison/spectrum_test/recorded_gain_search.py
```

The local run requires NumPy and the sibling collider checkout with its archived data. It checks primary comparison receipts pairwise, verifies archive tile digests, and rewrites the full measurements, witnesses and fit scores. [Executable](recorded_gain_search.py) · [Machine-readable results](recorded-gain-search.json) · [Underlying three-gain inversion](weighted-mouths.json) · [Collider clock measurements](https://github.com/muellerberndt/large-defect-collider/blob/65227738cf94125d9d795f996941efe260d80925/docs/LSS/data/compact-frequency-gaps.json)
