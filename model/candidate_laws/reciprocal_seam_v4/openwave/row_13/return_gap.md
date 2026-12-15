# What returns after a recorded seven-site span?

**The right triple cannot return to its three launch places by G28. At G35, after one recorded span, its conditional return probability is below .00090403 on N and above .00090407 on P.** These ideal bounds allow any coherent weak position at the start of the isolated flight. Keeping a record affects both later probabilities and the work paid through the switches.

[Seven stops](return_gap.json) · [Propagation](return_gap.py) · [Independent interval check](test_return_gap.py) · [Opening and right tag](gap_witness.md)

## 2a · A single intermediate record

Use the [same Level 202 radius 7,904 follow-up](single_extension.md) on each original low pair, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Keep the parked companion and every reciprocal update. Count continuing records including waits. The two paid strokes are at G14. The qualifying right triple starts on 353…355, holders 1557804375, 1557804374 and 1557804380.

1. On matched copies give a phase of zero or π to a positive at 355 after the strokes. This supplied operation commutes with the G price. It reverses the interference between weak-at-354 and weak-at-355. The two weak-tip rates at 357 **average to the unread charge-copy rate** of the [earlier comparison](gap_witness.md). Randomizing the phase equally and forgetting the draw erases precisely those same cross terms.
2. At G21 record one bit. Yes requires the right tag (empty 222…250, six stocks left, two positives with even sign and one weak right, total right charge −1 N or +2 P in thirds) with members at both 351 and 357. Keep all alternatives within each answer coherent. The coupled registers and sign test are supplied. Compare to omitting the bit.
3. On fresh trials stop at one of G28, 35, 42, 49, 56, 63 or 70. A return requires the right tag and three occupied sites 353…355. The seven readings are separate experiments, with no earlier return checks.

The first sweep after yes cannot bring both ends in. For example 351→352 waits until C, after A has already served 352→353. On the next sweep the calculation resolves a positive joint rate. Call the effect of yes S, and that of yes followed by a return at G35 R, on the three possible initial weak places. An independent sum over move and stay amplitudes uses 42-digit interval arithmetic, including electric waits and charged exchanges. Positive leading principal minors certify

    .00090403 S − R > 0  on N,       R − .00090407 S > 0  on P.

The right-isolated support remains in 338…371 through G70. With its charge fixed, the field entering this side is fixed. Left operations commute with the right evolution, and tracing them out preserves the inequalities even for correlated inputs. The proof concerns the specified binary record. A detector recording the middle seat as well could change the result. Using the .00090405 dividing value requires absolute error below 2×10⁻⁸ on a **conditional probability**, including implementation. No such precision has been demonstrated.

## What the inscription costs

At G21 the bit commutes with the active price. Bond 45–46 is vacant and the electric squares ignore the positive names. A degenerate pointer can take this answer at **zero immediate price change**. For the original inputs the bit changes the unconditioned G35 return probability by less than −77 per million on N and more than +16 per million on P for either phase. Both answers are included. Dropping the joint yes requirement in this comparison is essential.

At a later G use the [supplier comparison](switch_receiver.md). If Y and Z carry the propagated yes and no amplitudes, the extra cumulative mean loss due to keeping the bit is

    −2 Re ⟨Y, H Z⟩.

Here H sums the electric squares on the right panel divided by 108. To see why this suffices, the two sides of the empty interval never meet. Different right inventories or positive pair signs remain orthogonal under the terminal price. Within the qualifying sector any term on the left or constant in the intervening gap commutes with the right projection pulled forward. Even if the left reaches active bond 45–46 its contribution cancels. The debit difference includes all switch payments and every miss. Costs of constructing or resetting the apparatus remain separate.

On N, for each unit input within the right tag the largest eigenvalue of this debit difference at G28 is below −.00022 and the smallest at G70 exceeds +.00010. On the actual two-line family including all launches the difference is **below −.000036 at G28 and above +.00058 at G70**, in radians per continuing record, for either phase. Thus a sign at a single stop cannot specify a permanent price for the information.

The receipt uses trillionths for the two lines and their normalized sums at relative phases 1 and i. Each pair of lists gives zero and π settings. `span_then_home` counts both records, `copy_home` sums the branches and `free_home` omits the intermediate bit. The propagation uses 17,952 ordered words, checking the omitted outer exchanges on every turn. Use the [rotation checks](test_fragment_flight.py) and allow 10⁻⁸ per numerical pilot, or four times this on a reconstructed two-line form. The interval test above needs no rounded pilots. Additional error below seven per million on each unconditional return rate and .000015 per supplier mean comparison preserves the displayed signs.

This identifies a return to the same addresses. Both the paid initial separation and finite flight matter. The comparison does not show spontaneous dissociation, lifetime binding or a rest-energy scale.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_13
.venv/bin/python -B -W error -m "$m.return_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_return_gap"
~~~
