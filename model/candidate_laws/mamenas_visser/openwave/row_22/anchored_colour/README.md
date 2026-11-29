# A rising, screened work of separating two colour pins

**On the registered 20-cell cycle, holding two co-polarized colour pins costs 0.242843 exchange units at one bond and 0.337713 at ten bonds. Every increase is strictly positive.** Two simulated stations independently resolved the first six increases by counting sharp comparison signs. The smallest remaining increase, from nine to ten bonds, is 0.0000219430 units. A finite spectral bound establishes its sign from the same calibrated meter on the same material. The row retains **Partial** credit. [Counts](records.json) · [Exact ground-energy proof](PROOF.md) · [Current signed interaction review](../../../../../../openwave/mamenas_visser/row_22_interaction_review/README.md)

## Two sources in a polarized medium

The earlier opposite-pin experiment used the same calibrated cycle and free interior to obtain at least 0.506849 units at one bond and at most 0.244718 at ten. Here each of the 20 data ports has a dedicated neighbouring host pinned to the first colour mode. Two identified data ports are held in the same real coherent polarization with amplitudes 12/13 and 5/13. The probes share a material frame, independently of their distance. Every data and support bond costs one independently calibrated exchange unit when its sharp comparison reads minus. The source never chooses which bonds carry that cost. [Original mediated exchange and clock unit](../../observer_metrology/mediated_exchange/README.md) · [Local enrolment](DESIGN.md)

| Separation along the material cycle | Two-pin minimum | Connected work above two single pins | Increase from preceding separation |
| ---: | ---: | ---: | ---: |
| 1 | 0.242842919 | −0.094913930 | |
| 2 | 0.293889765 | −0.043867084 | 0.051046846 |
| 3 | 0.319765974 | −0.017990875 | 0.025876209 |
| 4 | 0.330735520 | −0.007021329 | 0.010969546 |
| 5 | 0.335060075 | −0.002696774 | 0.004324555 |
| 6 | 0.336725325 | −0.001031524 | 0.001665251 |
| 7 | 0.337361806 | −0.000395043 | 0.000636480 |
| 8 | 0.337603248 | −0.000153601 | 0.000241442 |
| 9 | 0.337691030 | −0.000065819 | 0.000087782 |
| 10 | 0.337712973 | −0.000043876 | 0.000021943 |

The empty floor is zero and each single pin costs 0.168878425 units. Each table entry allows arbitrary entanglement in the free two-mode interior. The last increase is more than 2,326 times smaller than the first. A simple product preparation bounds the total two-pin work by 75/169 units on a cycle of any length. The magnitude of the connected small-angle response decays exponentially with distance on longer cycles. Reversing one tilt reverses the direction of the small-angle force. Co-rotating the supports with both pins, or parking their couplings, gives zero work at every separation. [Ground and control calculations](spectrum.py) · [Integer trial preparations](vectors.json.gz)

## What observers recorded

Each station started 4,294,967,296 specimens per random-bond cohort. They prepared the explicit finite trial, chose uniformly among all 40 bonds and recorded timeouts, pluses and minuses. A routed comparison shuttles the full unknown stock through empty sites using the earlier native transfer. A support comparison meets across a physical seam. Across these cohorts every trial finished. The first station measured 26,074,746 minus signs at one bond and 36,247,975 at ten. The second measured 26,070,655 and 36,263,270. Their simultaneous 99% work intervals at one bond were [0.242642, 0.243039] and [0.242604, 0.243001] to six decimal places. At ten they were [0.337352, 0.337820] and [0.337494, 0.337962]. Both stations resolved each consecutive increase from one through seven bonds. The later three increases are inferred from the measured local exchange generator and integer spectral certificates. The estimates describe model trials and treat independent counts as the source of sampling uncertainty. [Original records](records.json) · [Count and certificate reader](verify.py)

An independent address-tag pulse ranged the same physical hosts on the complete carrier. At cycle separations 1 through 10 its shortest paths had **4, 6, 8, 5, 8, 6, 9, 8, 11 and 14 native seams**. All 5,120 starts arrived. The logs preserve each flight time and number of completed legs. At cycle distances three, five and eight, the full-carrier rod measures eight seams in every case and the static costs differ. [Physical addresses, rods and vacant shuttle paths](records.json)

The exchange phase and sign fix the local unit. The sum, routed bonds, polarized supports, pinned sources and preparation of the explicit trial are laboratory provisions. The static comparison measures the difference between relaxed energy minima. A physical end-to-end extraction of this difference into a battery would also require an implementation of reversible pin movement. There is no end-to-end battery measurement in these cohorts. If a physical implementation changes each of the 40 calibrated operators by at most η in operator norm, each minimum changes by at most 40η and a separation step by at most 80η. The smallest certified step applies to the exact finite apparatus. [Finite static work hypotheses](../../../../../../Lean/Screen/EndpointGroundWork.lean)

For full OW-22 credit a candidate-selected pair of unscreenable colour charges must produce sustained linear relaxed work against an independent spatial rod with a calibrated tension near 1 GeV/fm. This result establishes a growing attraction over a specified material cycle whose force is screened and whose physical energy and length conversion remains open. [OpenWave criterion and existing assessment](../../../../../../openwave/mamenas_visser/row_22_interaction_review/CELL.md)

## Replay

From the repository root run these four commands. The count-and-bounds reader uses only the standard library. The spectrum program recomputes all trial certificates without writing files. The mutation replaces the far-separation signs by the co-rotated control and must fail.

```sh
packet=model/candidate_laws/mamenas_visser/openwave/row_22/anchored_colour
module=model.candidate_laws.mamenas_visser.openwave.row_22.anchored_colour
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$module.measure"
python3 -B "$packet/verify.py"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m "$module.spectrum"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -m pytest -q -p no:cacheprovider "$packet/test_anchored.py"
```

Run `python3 -B "$packet/verify.py" --mutate` separately to exercise the rejection. The primary receipt is SHA-256 `a452fd3e173bb2412d6493a9a40a8fb902d06c76537c1d292a1ba64918534012`. The integer trial archive is `42dbcbcc0dc996e953ddc9143027a9b4cf0d07637a513b71733f7edab9d33eba`.
