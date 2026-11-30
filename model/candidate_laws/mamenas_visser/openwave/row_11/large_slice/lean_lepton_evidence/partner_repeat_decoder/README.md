# Resolve three neutral orbital tags with a repeated charged-partner comparison

Use the marked reference and the clear clock triplet on the archived 10M return through ports 8 and 9 of observer 7,961,444. Compare the actual booked gateway turn on each of the seven held dates. Each retained round reads two comparison signs and both final charge addresses. The same two outputs serve as the next round's offers. Test whether the signs select three neutral tags while both charges remain fixed to their independently calibrated sectors. [Original return and reference clocks](../NEUTRAL_PARTNER_RETURN.md) · [Held phase and charge records](../NEUTRAL_PARTNER_FIDELITY.md)

## Fix the decoder before the held trials

Prepare the neutral axial reference or either of its two circular lines in the transported frame. Use the same independently calibrated positive circular marked partner for all three. The supplied repetition uses the exact archived gateway turn on port 8 between two retained SWAP comparisons on the booked seam. It reads the final addresses before another rotation and follows their outputs without recreating either material. It repeats that comparison outside the ordinary repair schedule. Preparing the orbital lines and retaining both outputs are interventions on copies of the archived preparations.

Use the first booking's independent phase estimates to choose the shortest power-of-two setting from 32 through 2,048 rounds that gives a worst-tag classification probability above 0.997 in both calibration banks. Freeze that rule and horizon. At each held date infer the two sign rates from the separate phase calibrations and use maximum likelihood on the count of unlike signs. Keep all starts and report the original or exchanged terminal address separately. Copying the intermediate address is the control. It preserves both material tags and the sharp charge possibilities.

## Same charge rates and three resolved tag records

The calibration selects 512 rounds. On the seven held bookings, all three tags have a simultaneous 99% classification lower bound above **98.70%**, conditional on terminal charge exchange. The replay checks both charge orders in each round and verifies unit charge at one address with the same clear and marked tags on their output ports. The terminal charge transfers on half of all starts for every tag. The copied-address control gives the same half-transfer rate and a mean correct-tag rate of exactly one third with the equal launch prior. Each bank is drawn from the verified finite output laws and retains both terminal charge dispositions. [Counts and terminal records](receipt.json)

For clear and marked phases $a,b$, a retained pair of signs $s,t$ gives amplitudes proportional to $e^{ia}+st e^{ib}$ and $t e^{ia}+s e^{ib}$ for the two charge orders. Their squared magnitudes are equal for every word. This equality holds if the input order is reversed. The next round therefore accepts the same two tagged materials at their newly recorded addresses, and the unlike-sign count is binomial with probability $q=[1-\cos(a-b)]/2$. At fixed date the calibrated model predicts three distinct values of $q$ against the same marked partner. Copying the intermediate address makes $q=1/2$ for all three. [Finite exchanged-amplitude identity](RepeatedPartner.lean)

Retaining the sign history also limits coherence between tag lines $i,j$. For every saved word the relevant interference magnitude is bounded by the geometric mean of that word's probabilities for the two independently offered lines. Summing over the equal-order charge bins gives the single-round coefficient $\sqrt{q_iq_j}+\sqrt{(1-q_i)(1-q_j)}$. Since both address orders carry the same sign law, its 512th power bounds the normalized off-diagonal contrast across the exchanged cohort, even after calibrated per-word phase corrections. The largest such bound across all three pairs and seven held settings is **0.07929**. This applies when all transferred histories remain in the comparison.

The result gives three orbital labels from an interaction on the same repeated one-mark exchange. The repetition, charge read and orbital-line preparations are supplied. The three labels use one marked orbital standard and require an independent species identification and a selective native coupling before they can label neutrino flavours. [Finite physical charge and partner premises](../../../../../../../../Lean/Screen/ChargedCurrentDictionary.lean)

From the research root:

```sh
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m model.candidate_laws.mamenas_visser.openwave.row_11.large_slice.lean_lepton_evidence.partner_repeat_decoder
(cd Lean && lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_11/large_slice/lean_lepton_evidence/partner_repeat_decoder/RepeatedPartner.lean)
```
