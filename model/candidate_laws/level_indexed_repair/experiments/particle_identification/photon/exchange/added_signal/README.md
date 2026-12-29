# An added single payment lights a third collector door

**A freely issued payment from 1689 reached a collecting door that stayed dark for the signal alone and for the two-reference preparation alone.** This happened in two of four enrolled settings, even when both references had already been collected before the signal was released. The guide can route an individual payment differently because the earlier payments turned its doors. The comparison separates this response from a common passive linear optical mixer and photon counters.

## 2a · Three paying observers

Observers 1301 (L), 1311 (R) and 1291 (C) counted their own debits to the same physical collector, home 653. All three received a positive closing payment, including on blank trials. Source 1679 paid the common mixer 1676 twice through its reference rail. The optional signal was one freely released job at 1689. In the overlap trial 1676 recorded both references, then the signal, before its first issue. In the delayed control the two reference collector debits were already in the observers' books. Each row uses the same four equal-weight instrument settings. The single and double calibrations selected those settings. [Plan](PLAN.md) · [Closed windows](books.json.gz)

| Inputs | Collector counts across four settings |
| --- | --- |
| Blank | Empty four times |
| One reference alone, or signal alone | L twice, R twice |
| Two references alone, or one reference and signal | LL once, LR twice, RR once |
| Two references plus signal | LLR once, LRR once, LRC twice |
| Signal added after complete reference collection | The same four outcomes and all the same directed totals |

Observer C paid its collector-facing door on its **own credit 2** in both positive settings. On each, L and R still registered their earlier counts. In the delayed control the signal was the sole remaining free input, so its extra collection can be assigned to it. On the overlapping releases this is a marginal count. The third door emerged in the held readout. The acquisition then added C's independent close and expanded the physical collars from 12 to 24 and 25 so every flight reached its actual collector. All 28 windows replay identically on the two larger collars. [Acquisition](acquire.py) · [Independent endpoint and dose checks](read.py)

## Why one extra quantum would give a different reading

For a lossless balanced optical splitter, a two-photon Fock input on the reference rail gives either counter dark probability 1/4. When an otherwise identical single photon is added at the other input, the output state is proportional to $\,(c^\dagger+d^\dagger)^2(c^\dagger-d^\dagger)|0\rangle$. Including the factorial norms, the probabilities for 0, 1, 2 and 3 photons at a specified port are **(3,1,1,3)/8**. For a fully distinguishable single they are **(1,3,3,1)/8**. The observed dark probability instead fell to **zero at both L and R**. If the calibrated same-mode two-reference binomial law held with a hidden shotwise transmissivity $T$, the single and double readings would give $E[T]=1/2$ and $E[T^2]=1/4$, forcing $T=1/2$ on this enrollment. The native calibrations alone do not identify the temporal or polarization modes. [Two-input Fock-state interference](https://arxiv.org/abs/quant-ph/0612006) · [Earlier number controls](../number/README.md)

For two pure identical references and a signal of squared mode overlap $x$, the signal decomposes into a matched and orthogonal component. A counter blind to the distinguishing mode sees their mixture. With uniform independent detection efficiency $\eta$ the predicted change in dark probability is $\eta(1-\eta/2)[x\eta-(1-\eta/2)]/2$. A perfectly matched photon therefore raises the dark fraction whenever $\eta>2/3$. With ideal counting an overlap above one half suffices. These are predictions for a separately calibrated optical device.

**The third observer tests a weaker premise, without requiring matched photons.** For a common fixed passive linear device, the detected number at C is a quadratic expression in its input field operators. Independent number inputs have zero mutual first-order coherence, so their *mean* counts add, regardless of higher-order interference, distinguishable modes or additional loss ports. The separately measured reference-pair and signal means at C were both zero; together the mean was **1/2**. A common additive background cancels against the blank. Thus the four mean-count measurements cannot all lie within less than **1/8 count** of such an additive account. The conclusion requires unchanged reference and signal modes upon combining, common analyzer selection and calibrated counting. Input-dependent routing or a nonlinear medium fits the records.

**The native constraint holds beyond these 28 exposures.** With identical starting doors and working stocks, add one extra grant. The entire earlier legal payment sequence is still legal: along that sequence the extra stock remains in reserve at its original site. Complete the remaining work. By uniqueness of stabilized payer counts and cyclic door order, every directed count equals or exceeds its former value, including each collector-facing door. Thus a given meter cannot become dark through an extra grant under any commonly enrolled setting. Delaying admission until reference clearance gives the same completed counts. This argument applies to count-through-clearance with fixed detectors; a time gate or a feedback rule that changes the instrument defines another test. [Finite settlement theorem](../../../../../../../../Lean/ObserverPatchHolography/PayRule/Settlement.lean)

The earlier single releases already show an exclusive spendable count. Here an added single challenges the *interference* interpretation and identifies a memory-sensitive output on the same law. This excludes the specified passive optical account of these ports. It leaves other detectors, nonlinear optical interactions and the identification of a travelling electromagnetic excitation open.

Run `python3 -IBS read.py` for the records and exact optical arithmetic, and `python3 -IB acquire.py` for both native collars.
