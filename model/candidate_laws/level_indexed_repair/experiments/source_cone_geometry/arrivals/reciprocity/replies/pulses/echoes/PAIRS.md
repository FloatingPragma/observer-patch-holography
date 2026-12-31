# Can shared arrivals restore the comparison through a changing relay?

This is a follow-up on the [registered test](PLAN.md) of level-indexed repair v0.1. The final law remains open. On the 32 controls with both clocks running, both periods were predictable at each end. With 32 held at one resident initially, the steady forecast missed 140 of 1,600 direct returns and 356 of 4,800 returns taking detours. The relay's own departure record removed the discrepancies. We have seen these timings. This is a new reconstruction on those books.

## 1 · What information can replace the relay report?

On the spine every relay except 32 pays every side on every visit. At 32 at least two inputs always pay. An omission on a particular exit forces its next payment one visit later. Thus two adjacent launches have the very same first reachable final ticket on the direct route exactly when the first of them had to wait. This comparison uses identity alone. It never uses the difference of two receipt numbers as a duration.

Take 121 successive calls on the direct spine, starting at registration, and form 120 equality bits. Also start a train in the reverse direction at the dispatch reached by that registration. These exposures cover the 100 tests and the later crossings caused by a detour. The checker may match the direct chains in all relevant books. The reconstruction receives only the two bit strings and the original two calibrated endpoint words. Keep the two arrival clock readings, all detour tickets and the relay report out of the computation. Separate whole-chain comparisons after settlement from what an isolated receiver could learn.

## 2a · What is independently predictable?

Recover the delays in each direction without seeing the local times. On the direct route subtract the inferred wait from each observed arrival position. The result should transfer all the intervals. At 32 a detour encounters a different member of the train. Determine which one by following the calibrated words up to that point. Predict the two arrival positions and every local wait on each detour and its return. Count how often the ordinary forecast and the identity-based reconstruction disagree. Shift the two equality lists by one place as a control.

## 2b · Physical interpretation

A shared final ticket excludes any strictly increasing map between these particular launch and arrival sequences. It does not show two messages were encoded in the final payload. Report the scope in which the observations separate an additional relay wait from the rest of the journey. Test whether the split of the remaining duration into propagation and regular service is unique.
