# U reads a relative sign

**2a · OW-03 and OW-30 calibration.** Keep the same two openings. On each, one operation leaves U's first yes/no answer unchanged. It also leaves the overall odds of each answer at one half. Follow it with a second operation and that first detector now changes from **no on both openings to yes on both**. The sign description fits all six pairs. Two bits of classical memory explain the result too.

[Predictions published before acquisition](https://github.com/FloatingPragma/observer-patch-holography/blob/d9cdde3fe0fbbe15a4ae124e22646bc2e94c1a68/model/candidate_laws/level_indexed_repair/experiments/collective_current/phase_transport/half_rate/independent_time/SIGN_PLAN.md) · [Play U's receipts](https://ldc.floatingpragma.ai/?view=openwave&experiment=relative-sign) · [Books](sign_test.json.gz) · [Reader and acquisition](sign_test.py) · [What a three-level fit requires](SIGN_FIT.md)

## Ask U twice

Give equal weight to openings 54 and 1. Use the [seven buyers and local permissions](../../../../../openRSI/commands/MIX.md). G acts on counts, T and J on payer marks. The laboratory selects the permission sequence. There are no new grants or resets during it. U counts incoming payments. U asks whether C paid during the same uninterrupted run of receipts as the sixth payment from P, then asks the same for S. Each group closes with a payment out of U. Write yes as 1. The two questions can be answered from U's book alone.

| Preparation | Continuation | U on 54 (P6, S6) | U on 1 | Mean issues by seven buyers |
|---|---|---|---|---:|
| GG | GG | 11 | 00 | 84 |
| TJ | GG | 10 | 01 | 84 |
| GG | GT | 01 | 00 | 85 |
| TJ | GT | 11 | 10 | 83 |
| GT | TJ | 00 | 01 | 85 |
| GG | TJ | 10 | 01 | 84 |
| TJ | TJ | 11 | 00 | 84 |

The agreement of the two answers already distinguishes the first two rows. GT makes the distinction visible at P alone. Putting GT first removes this change. A second TJ restores both answers. We used separate copies for the continuations. For each prefix GG and TJ, **all 14 books**, their segment boundaries and the V marks delivered at C agree up to the choice of continuation, on each of the four openings and six mounts. The two different prefixes themselves leave different records. Even the equal mean 84 hides individual costs of 84 and 84 versus 82 and 86.

## What was predicted

The [earlier controls](COMMAND_FOUR.md) included GGGG on one mount. We tested seven four-command sequences on 54, 3, 14 and 1 on a whole Level 5 sphere and two bounded Level 202 scans, each in both receipt priorities. U, C, V, P and S are respectively 2034, 2039, 1998, 2045 and 1941 on Level 5 and 65180, 65183, 65166, 65157 and 65171 on the patches. The ordinary stop covers P6. A passive copy continues two half-services for S6. Clock dates below count only receipts.

All **168 paths** returned. All **336 answers** matched the frozen table and the separate [C and V reading](../../../../../openRSI/commands/MARKS.md). The seven terminal purchase reports per path matched all **1,176** earlier reference quotes. For initial and final bits $(x,y)$ and $(x',y')$, four commands cost $84+2(x'-x-y'+y)$ measured issues. The six pairs per mount and word give 252 joint distributions by regrouping these paths. These are exact counts on a supplied menu. They give no sampling precision for other openings.

## Can C and V also reconstruct U's dates?

**Retrospective check.** Let $k=2,\ldots,6$. At C's $k$th receipt from B, take the two bits $x_k,y_k$ from C and the delivered V mark by the earlier rule. Put $d=\max(x_2,y_2)$. Write $P<C$ if U lists P before C in its local intake priority. U's receipt indices are

$$
p_k=3k-2+d-\mathbf{1}_{P<C}(1-x_k),\qquad
s_k=3k-1+d+\mathbf{1}_{C<S}e_k .
$$

For $k=6$, $e_k=1-y_k$. During a command use a second local fact. Find C's $(k+d)$th payment to U. Set $e_k=1$ if the immediately preceding entry was a payment **to W**, and zero if it was a receipt **from W**. Only this last comparison needs the additional entry. This is a reconstruction after comparing books. No command or opening label goes to the reader.

Using the passive value at every step misses 114 dates here and 128 in the earlier four-command study. The corrected comparison matches all 1,680 dates here and all 640 in that earlier archive, with four GGGG paths in common. On Level 5 with reversed priority the dates are (16,17) for 54 and (17,18) for 1 across all seven words. On the first 202 scan in ordinary priority, GGGG gives S6 at 18 on both, while TJGG gives 17 and 19. The matched binary probabilities do not imply matched timing or indistinguishable complete notebooks.

## Scope and replay

A physical second operation works on this paid comparison. The two-bit model and the [phase model](SIGN_FIT.md) agree on the measured distributions. Identifying a freely recurring phase with the independently measured energy of one released body remains open. These receipt dates give neither a flight duration nor a wavelength. The controller, choice of openings and weighting remain laboratory inputs.

Run `python3 -IBS sign_test.py` here. With the native dependencies, `python3 -IB sign_test.py --native` repeats all paths and requires byte equality. Both checks passed.
