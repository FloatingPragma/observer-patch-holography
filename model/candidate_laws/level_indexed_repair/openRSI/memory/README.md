# An early test of the memory needed for a return

**[Physics Commons PC-001823](https://openrsi.foundation/openrsi-physics/commons/p/PC-001823/) · 2a and 2b · level-indexed repair v0.1.** P receives the same visible signal at launch in two preparations. In each, the signal returns three contacts later on half the trials. Its chance of returning after six contacts is **one quarter in the first preparation and zero in the second**. A test using fresh starts alone would miss the difference.

Three earlier measurements suffice to justify the squared-probability lower bound in the first preparation and reject its memory assumption in the second. They are made on separate windows. The calculation uses neither a test at the midpoint on the scored run nor a bound on what that test would have disturbed. There is no assumption that a list of hidden labels is complete.

* [Return criterion and proof](criterion.md). The exact worst-case answer with arbitrary dependence, the controls needed to obtain it and the obstruction when no observation constrains the untreated future.
* [Two detectors on the same contact clock](experiment.md). The independent physical reason that the early readings constrain the return, the preparations and the adverse control.
* [Replay](check.py). Run `python3 -IBS check.py` in this directory with Python 3.10 or later. It uses two existing local archives and integer or rational arithmetic.

## Other ways to check a natural return

* [Sharp transition and tail bounds](SHARP.md) use a declared fresh input. Even perfect control of the joint return leaves the hidden conditional error open if that input could be known in advance.
* [A choice after receipt 88](../../openwave/anchor_test/full_opening/release/late/FRONT.md) leaves every pair of the three control bits fair and allows every joint return mass from zero to one half. [A laboratory reading worker 22](../../openwave/anchor_test/full_opening/release/late/DUAL.md) realizes both endpoints on separate copies using a clock mark and one optional grant.
* [A stop at receipt 88](LATE.md) predicts whether W's receipt 89 comes alone, independently of 29 workers' other readings. On this separate whole opening the two marginal frequencies can stay at one half while the joint probability varies from zero to one half.
* [Two separated readouts](PORTS.md) use other pairs of terminal settings. For the proposed apparatus a local model with the correct visible Markov rule and a quantum alternative have identical control statistics. Their predictions at the scored settings differ. Terminal locality is an added premise.

## What the test licenses

Let X and Y indicate returns at one and two lags with the launch label fixed. Write p for the probability of X, r for the probability of Y and J for the probability of both. The part of the Markov argument used by the witness is J = p². For its lower bound it suffices that J ≥ p². In particular r ≥ J. A floor J ≥ p² − κ licenses r ≥ p² − κ. The controls test the **naturally arriving population with its actual weights**. Full Markov behavior would also make predictions for other histories, labels and lags.

Here the visible label is whether exactly one of two branches pays P. Supply two mixtures of openings and retain a block label assigned at preparation. At each of two placements the early marginal readings give the following sharp intervals using only those block means and the proved relation between the early and later payments. The width parameter is 1/32 in this table.

| Preparation | p | J allowed by controls | Return probability among natural arrivals, J/p | Recorded r |
|---|---:|---:|---:|---:|
| Matched | 1/2 | [1/4, 9/32] | [1/2, 9/16] | 1/4 |
| Crossed | 1/2 | [0, 1/32] | [0, 1/16] | 0 |
| Either, erase block labels | 1/2 | [0, 1/2] | [0, 1] | varies |

The width can be made arbitrarily small, including zero, by varying declared mixture weights. The same two preparation classes give the same three pooled control means. Losing the assignment to blocks loses the inference. A classical model gives both outcomes. The missed return in the crossed preparation cannot establish a failure of macrorealism.

This is a construction for the stated return test on an apparatus with two observable precursors. It supplies an experimental criterion for other apparatuses where the same kind of comparison can be made. A generic black box with only a reset and a final answer need not admit such controls. The clock is P's local count of receipts. No duration in seconds or quantum behavior is inferred.

## Relation to prior work

[Zhou et al.](https://arxiv.org/abs/1209.2176) benchmark stationarity and Markov behavior in a two-state experiment. [Vitagliano and Budroni, §III.2.2](https://arxiv.org/abs/2212.11616) discuss the dependence on the assumed state space. See also [Emary, Lambert and Nori](https://arxiv.org/abs/1304.5133) and [Kofler and Brukner](https://arxiv.org/abs/1207.3666) on measurement disturbance.

[Qian's contribution 9476](https://github.com/OpenRSI-Foundation/physics-commons/issues/9476) identifies the natural-arrival quantity J and gives [conditional bounds](https://github.com/QingyunQian/OpenProblemHunter/blob/6dd4721417999b9ab86af602b846cf836f4f9eda/problems/PC-001823/proof.md) with two unverified budgets coupling a tagged and an untouched history. Sharp probability bounds over possible response tables are an established method, as in [Tian and Pearl](https://ftp.cs.ucla.edu/pub/stat_ser/r271-A.pdf). The contribution here is a choice of early records with a verified implication on the same physical histories. It removes the need to infer an untreated future from an invasive tag. No priority claim.
