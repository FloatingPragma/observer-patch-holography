# An unbiased gateway hold separates orbital phase from a charge-only term

The archived Mamenas–Visser level-13 contacts are 187/10 to 185/8, 1643/8 to 1642/10 and the degenerate control 138/3 to 185/0. Two simulated stations keep the handed clock and the third-stock detector fixed while replaying all nine prefixes of the eight reciprocal gateway signs. Each common turn acts at both endpoints. Neither endpoint receives an asymmetric reference turn during the test hold. The receiver applies its separately clocked reference only afterward. The complete four-sign law on the cold contour equals the zero-exposure law at every recorded prefix. [Design and scope](DESIGN.md) · [Original signed receiver](../native_handed_field/README.md) · [Complete outcome receipt](records.json.gz)

A separate comparison preserves coherence while replaying the two actual endpoint histories of incident internal turns. The full two-sweep tapes give nonzero retained orbital quadratures of about **0.0720** and **0.0843**. A matched comparison with conjugate cold and upper references changes the sign of these inferred quadratures. Their charge-only half-sum is exactly zero on the replayed law. The largest simultaneous counting and reference radius for the two-sweep charge comparisons is below 0.004756. Writing the charge address makes the odd expectation zero. The ordinary local sector read has the same effect. The degenerate gateway yields a full sign tape and has no independently orientable spacing on this reader. Equal and opposite supplied scalar phases give opposite outcomes when the real fringe is large enough, so the absence of a scalar term is a result on the stated receiver domain.

The measured contrast compares two orbital preparations. If their complex cross amplitude is (z) and its conjugate, an orbital-independent phase (e^{iphi}) gives a mean signed component (operatorname{Re}(z)sinphi). The raw orbital component cancels exactly. All comparisons retain the rejected cold-block counts. This restricts the null to a charge-only phase visible on that block with an independently calibrated fringe. [Finite phase and refund implications](UnbiasedLenderField.lean)

Separate readouts of both sector ladders give zero common-generator work for cold shared turns and for the actual native loan and refund. Every unrecovered charge remains in the four-lot ledger. The incident-turn replay supplies internal excitation even when both charges return. In the same both-loaned and both-refunded branch its approximate per-gateway increments are **0.396** and **0.995** in the local native work charts. Reading the matched levels independently before and after refund gives the same energy sums within counting and clock error. The native two-end exchange preserves those rung sums. These increments arise during the incident turnover, with zero work from the subsequent native refund. They do not supply a charge-signed field potential on either recorded arc.

**OW-02 scope.** The published M10 row calls for a dynamically selected localized electron preparation with a second physical observable independently fixed by the 511 keV anchor. The held-phase experiment compares archived charge records and common spectral work. An independent native signed field and the complete rest-work measurement on a freely held return are still required to use those quantities for the electron criterion. [Official criterion and result at the checked head](https://github.com/openwave-labs/openwave/blob/6112a1137702854cfc87213d30f25e3d95df664d/MODELS.md#L436)

## Replay

From the repository root:

```sh
python -m model.candidate_laws.mamenas_visser.openwave.row_02.unbiased_lender_field
```

Add `--archive PATH` to authenticate the saved gateway and internal words against the sphere archive. The numerical audit uses the prior native lender and handed contact implementations and the archived sphere step decoder. The saved banks are seeded draws from the computed law. Verification compares against the existing receipt. Run the finite check from `Lean/`.

```sh
lake env lean -j1 -DwarningAsError=true ../model/candidate_laws/mamenas_visser/openwave/row_02/unbiased_lender_field/UnbiasedLenderField.lean
```
