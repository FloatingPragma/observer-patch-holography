# Can observers recognize a formed pair after ordinary release?

A strict comparison turns a double and a vacancy into two singly occupied sites. The existing terminal correlation experiment reserves the forming partner. Here a new instrument reads every station in a fixed population at the close of its ordinary primary contacts, before any terminal reservation. Each station uses the same local analyzer. It has one outcome for each weak sign and a third for everything outside the weak sector. Stations compare results after acquisition. The finite question is whether the weak correlation survives further ordinary services at both ends.

## What the existing third observers can see

In the original Level 10 and Level 202 material archives, select an edge serviced first at both ends with a strict 0,2 or a quiet 1,1 reading. Require two later services per endpoint and four distinct outside observers. The selection uses the six stations’ mutually verified receipts and excludes contacts outside the certified core. Each later observer measured the former endpoint at one unit. Compare the four-receipt sequence, including absolute booking depths, slot at each end, outside observer’s own sharp value and quiet decision. Stations are identified by their roles in the four comparisons, with the two launch sites ordered by native address. The launch measurement and addresses are withheld when matching sequences.

| Existing archive | Formed pairs with four outside reads | Formed pairs with a complete match to a quiet 1,1 launch | Distinct traces shared by the two launch classes |
|---|---:|---:|---:|
| Level 10 whole sphere | 75,088 | 24,321 | 20,206 |
| Level 202 certified core | 48,222 | 13,104 | 11,328 |

In these matched trials even the four local readouts together cannot identify the original weak correlation. An unmatched trace in a finite archive does not establish a unique identity either. [Original receipt test](outside-readers.json) · [Selection and matching](outside_readers.py)

## An unreserved local measurement

Use the material preparation and service order of the published v3 runs. Replay the paired sharp observations at each serviced edge, then apply the actual seven-level write columns to the strict double–vacancy inputs. Tracing the written collar gives the weak singlet. The quiet branch restores its staged stock. The executable verifies the full 49-column identity of the write followed by its adjoint. On the quiet sector the coarse guard passes that restoration, including on a stock entangled with a spectator. It follows that the weak correlations of a formed pair persist across all its subsequent quiet primary services. A singly occupied stock can only encounter that quiet branch. [Material repair](../../SPEC.md) · [Blank-seam write](../../../../../model/experiments/joined_seam/replay.py)

The added local effects are (Pweak − σ)/2, I − Pweak and (Pweak + σ)/2. Here σ is the registered weak Pauli component on the two weak levels and zero on the other stock levels. Embed the launch in the common native weak chart before the terminal chart operation. Repeat the release 128 times for each of X, Y and Z using fresh simulated readouts. No station receives a formation label, partner address or outcome instruction. The Born sampler carries the repair circuit’s disjoint entangled output pairs to evaluate the two local effects jointly. It uses the same effects for independent, held-reference carriers. A dense four-site calculation with crossed pairs checks all 243 outcome probabilities on the three axes and distinguishes true partners from unrelated sites. The control removes only the pair correlation before readout, replacing the two-stock density by the product of its local marginals. Neither station alone can distinguish this control from the original weak pair.

On Levels 1–4 the added instrument reads every station on the whole sphere. On Level 202 it reads every station in a radius-64 physical gateway neighbourhood of the registered central observer, chosen before looking at a formation. Its 6,241 stations, their compared neighbours and the birth partners used to compute their marginals are certified inside the core. The 249 enclosed strict formations include 110 with at least one later service per endpoint and 21 with two services each. These are fresh simulated meter readings on the archived sharp preparations. The original Level 202 archive supplies the paired native contacts, enrollment and ordering.

| Added-meter domain | Opposite weak signs after at least one later contact per end | Opposite signs after two later contacts per end | Same four-contact comparison after removing correlation |
|---|---:|---:|---:|
| Complete Levels 1–4 | 45,696 / 45,696 | 8,832 / 8,832 | 4,418 / 8,832 |
| Named Level 202 neighbourhood | 42,240 / 42,240 | 8,064 / 8,064 | 4,074 / 8,064 |

Two independent initially held load-one stocks each give the weak outcomes with probability 1/5 per sign. Their predicted opposite-sign probability is therefore 2/25. On Level 202 the two local meters gave 49,760 opposite readings in 618,624 comparisons of such held pairs. The three-outcome aperture admits all backgrounds, including colour, double and vacant stocks. [Level 202 meter results](core-meter.json) · [Whole-sphere meter results](free-meter.json)

For each prepared stock, assigning ±1 to its two weak signs and zero to the third outcome gives a local three-component expectation vector of norm at most one. For any separable two-stock preparation the sum of the three equal-axis correlations is therefore at least −1 by the vector dot product and convexity. The paired local effects give −3 for the surviving formed pair. A finite-count test can even choose one pair using only its earlier service receipts. If its release were separable, the sum of its three probabilities of opposite signs would be at most two. This follows since twice each opposite-sign probability is the probability that both stocks are weak, at most one, minus the measured correlation. For 128 independent preparations on each of the three fixed axes, the probability of always reading opposite signs would then be bounded by (2/3)³⁸⁴, less than 3 × 10⁻⁶⁸. This bound needs identical source preparations across axes. It uses no independence assumption between different pairs on a sphere. This distinction survives the maximum four later services available after birth under the three-offer primary batch. The exact finite inference uses the registered sharp guard, strict write, quiet restoration, aligned weak axes and independent detector preparations. Journal renewal subsequently exchanges sharp facts. This establishes freely released pair-correlation stability on the available primary history. Identifying an effective particle carrying this correlation remains a separate premise for row 4. OpenWave sets no numerical lifetime threshold. Mobility, longer material evolution and physical lifetime would each require their own observer readout.

## Blind localization after release

On the complete 320-observer sphere, the reader searched all 51,040 unordered pairs of stations using only their signed X readings after release. It retained pairs with opposite signs in all 128 matched preparations and tested those addresses on the independently sampled Y and Z panels. All six source and control panels matched the registered detector digests. The formation receipts were opened afterward to score the identifications.

The X panel located 20 pairs. All 20 passed on Y and Z and matched the 20 recorded formations, including all three that had undergone two further ordinary contacts per endpoint. The product preparation retained the same individual outcome probabilities and yielded zero identified pairs. This establishes that observers can locate the surviving two-site correlation from repeated local measurements, without a partner lookup. A particle interpretation in an individual observer’s effective field history remains open. [Blind search and exact addresses](blind_localization.py)

## Reproduction

With the pinned RER checkout and NumPy and SymPy, run from the RER root:

```sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.free_meter --verify
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.blind_localization
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_04.core_meter LEVEL202_MATERIAL --verify
python3 -B model/candidate_laws/reciprocal_seam/openwave/row_04/outside_readers.py LEVEL10_MATERIAL LEVEL202_MATERIAL --verify
```

The small-sphere archives and manifests are in the candidate’s v3/runs directory. The Level 202 measurement uses rows.u8, neighbors.u32, reverse.u8, keys.u64 and core-mask.u8 from the certified radius-3,000 material release. The Level 10 comparison uses rows.u8, neighbors.u32 and reverse.u8 from that level’s material release. Each replay checks the original digests. Booking depth orders contacts. Converting those intervals to an observer’s proper seconds requires an independent clock comparison. [Run data](https://floatingpragma.ai/experiments/lss202-data.html#reciprocal-seam-v3)
