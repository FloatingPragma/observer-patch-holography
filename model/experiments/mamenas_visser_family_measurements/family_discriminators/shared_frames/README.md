# Which colour names can unaligned observers agree on?

Two observers with independently oriented icosahedra resolved **two classes of prepared colour templates with one copy, three with two copies, and four with three copies**. Giving each four-copy launch a single physical reference polarization let both observers name all eight templates. The same test worked with a reference produced by actual sphere repair in **79 of 80 level-12 cells and 73 of 80 level-13 cells**. The eight unresolved cells retained explicit ambiguous names. [Blind counts](results.json) · [Complete held sphere banks](native_reference.json.gz) · [Compare the readouts in the Atlas](http://127.0.0.1:8765/#hypotheses/shared_frames)

The templates are the eight normalized traceless two-triplet preparations used in the colour catalogue. On each fresh launch a common orientation is hidden from the receiving station. A new launch draws a new orientation. The possible charts are precisely the 60 proper rechartings of the wired cell. The preparation supplies the requested number of copies and the named local reference templates. In the two original stations the reference and test copies receive the same registered native word from level-13 cell 0, port 0 or port 3 respectively. This common service cancels in the comparison. Entangled colour pairs and their co-preparation with the physical reference are explicit experimental resources. [Frozen protocol](PROTOCOL.md) · [Colour preparations](../../../mamenas_visser_defect_catalogue/particle_search/colour_and_nucleons.py)

## Which distinctions are possible without an orientation marker?

| Uniformly hidden orientation shared within one launch | Names with identical full measurement distributions |
| --- | --- |
| One prepared copy | {g1, g3, g4, g6, g8}, {g2, g5, g7} |
| Two identically oriented copies | {g1, g4, g6}, {g2, g5, g7}, {g3, g8} |
| Three or more identically oriented copies | {g1, g4, g6}, {g2, g5, g7}, {g3}, {g8} |
| Orientation randomized independently on every copy | The two single-copy classes at every depth |
| Source and detector coordinates registered | Eight individual templates with one copy |

Each comparison reads two local exchange signs. Their product exchanges the joint pair and has mean equal to the squared overlap of the two prepared rays. With k separately prepared copies and one common, uniformly hidden chart, the product of the k comparisons has mean `Mij(k) = average_R |⟨i, Rj⟩|^(2k)`. In the experiment each bank retains the whole histogram of negative comparisons. From fresh banks of 2²⁴ starts per setting, the two observers independently classified eight anonymous sources against eight measured standards. All classifications in both labs reproduced the table at depths 1–4. The signed-mean half-width is 0.001338 at simultaneous 99% confidence. A source in the wrong port sector was refused on all starts. [Complete detector model](__main__.py) · [Direct estimation by controlled exchange](https://arxiv.org/abs/quant-ph/0203016)

There is an exact upper bound on what any instrument could distinguish under the stated frame distribution. Let Aᵢ denote the k-copy ensemble obtained by summing its density operators uniformly over the sixty orientations. Finite group reindexing gives `tr(Aᵢ Aⱼ) = Mij(k)`. Thus `Mii + Mjj − 2Mij` is the squared Hilbert–Schmidt distance of the two averaged ensembles. When it vanishes every terminal effect has the same probability. For g3 and g8 all three second moments are exactly 3/32. At three copies their squared distance is 2041/81920. The cyclic permutation of the three coordinate axes is itself a proper rotation of the cell; it relates the three members within each of the two permanent triples up to an irrelevant ray phase. Even arbitrarily many co-oriented copies have identical distributions within each such orbit. The bound concerns one uniform hidden chart per launch. An independent physical reference alters that premise. The exact certificate represents twice each rotation by integers in the golden number field, verifies all twelve port images and determinant +1, and evaluates all overlap moments as fractions. [Exact arithmetic](orbits.py) · [Finite recharting and Gram implication](FrameReadout.lean) · [Communication with a hidden frame](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.91.027901)

## What a single physical reference changes

Three copies enter the orbit comparison. A fourth enters a simultaneous comparison of one material leg with a co-rotating ray. Its squared coordinates are 0.1, 0.3 and 0.6 in the source frame. That leg has exactly four possible responses in this test, 0.20, 0.35, 0.45 and 7/15. Their classes cut across the orbit classes. The observers retain both records on every launch. Each observer correctly named **8/8** anonymous sources. With an independently randomized reference every marginal returned one third within counting uncertainty, and every lot was refused against the attached-reference calibration. Silently cycling only the reference orientation made the stations agree on six wrong names and refuse the other two. A cross-check of the reference is therefore an experimentally consequential part of naming these preparations. [Fixed joint comparison](BEACON_PROTOCOL.md) · [Related native endpoint measurements](../gauge_bosons/README.md)

The native-reference test substitutes the actual polarization delivered by the original two-sweep word at the first sector-zero port of each enrolled cell. The working stock starts along the primary formation experiment's x-polarization. Fresh pair templates are prepared in the same cell frame after that reference has returned. The two stations read the joint orbit and polarization comparisons as the whole source is recharted. This uses a single named orbit reference, g3, for all 1,280 anonymous lots across the 160 cells. Each cell has its own independently measured standards and blinded trials at both stations. [Frozen sphere selection](SPHERE_PROTOCOL.md) · [Formation preparation](../../../mamenas_visser_formation/README.md) · [Complete source words](../../family_hypotheses/sphere_replication/bookings.json)

| Reference | Level 12, correct unique lots in both labs | Level 13, correct unique lots in both labs | Cells resolving all eight lots |
| --- | ---: | ---: | ---: |
| Local native output | 636/640 | 612/640 | 152/160 |
| Same initial stock with repair parked | 320/640 | 320/640 | 0/160 |

Both levels had a complete identification somewhere in every one of their 20 root faces. The native arm produced 32 ambiguous lots and zero wrong identifications. The two-lab decisions use a simultaneous 99% signed-mean allowance of 0.001368 per measurement across the held sample. These are identifications of the prepared templates. To infer a gluon, a further premise must attach the same internal measurement and its reference to the matter current of a native propagating excitation. [Sampling and complete joint counts](native_reference.json.gz) · [Independent fixed-momentum discriminator](../../family_hypotheses/momentum/README.md)

## What survives for the four weighed material returns?

On archived ports 1, 2, 4 and 10 in sector one, two fresh copies of the aligned return went through the axial or signed circular filters of the recoil experiment. The observers used all 16 pairs of local polarimeter settings to reconstruct the probability of the invariant trace-singlet comparison. Both enrollment stages and all nine accepted outcomes were counted in each bank of 2²² starts. The least populated accepted setting still retained 27,136 trials. For vectors v and w in a common real frame the probability is `|vᵀw|²/3`. With equal axial or opposite circular selections both stations measured approximately one third. Equal circular selections returned zero within their intervals. Independently reorienting the second circular member gave one ninth. At all four ports a comparison can therefore determine the relationship between the circular labels without assigning a laboratory-wide handedness or an electric charge. A single invariant reading cannot tell the two equal-handed preparations apart. [Measured polarizations and refusals](results.json) · [Material selection and prior recoil](../../rest_mass/README.md)

Run from the RER root.

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m model.experiments.mamenas_visser_family_measurements.family_discriminators.shared_frames --check
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -W error model/experiments/mamenas_visser_family_measurements/family_discriminators/shared_frames
(cd Lean && lake env lean ../model/experiments/mamenas_visser_family_measurements/family_discriminators/shared_frames/FrameReadout.lean)
```

