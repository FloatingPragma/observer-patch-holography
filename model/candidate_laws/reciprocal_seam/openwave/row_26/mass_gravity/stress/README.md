# An energy-neutral source that separates two possible gravitational weights

The reservoir observers can prepare two ensembles that do zero **mean** material work. In each, the complete set of touched bonds gains **8/17** units in its load reading and loses **8/17** in its exchange reading. The ensembles have different vacancy-location entropies. This gives a local source with a quantitative null prediction for an independently calibrated exterior clock or balance. [Exact records](result.json) · [Finite source and uncertainty theorems](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)

The degree-three arm now has a stationary preparation. Two reservoir observers retain their even or odd exchange reading on one held dimer. Each outcome remains stationary throughout the commissioned hold. The matched guard's material energy changes by zero or −1 according to that outcome, giving −½ on average. A two-level store could take up the released unit on the odd branch. The stress and energy of the supporting assembly require their own readings. [Stationary preparation, controls and work-store test](PARK.md)

## What the observers compare

On the complete Level 2 sphere the shared guard is 304 and the three reservoir observers are 237, 319 and 94. On Level 202 they are guard 1597173357 and reservoirs 1597173335, 1597173352 and 1597173375. The commissioned comparison starts a neutral vacancy at one reservoir. A tour moves it to the guard and restores all intermediate stocks and electric readings. Each arm uses its **own** initial preparation as the blank. The arms have a common final preparation within each network. A detector that examines only the final guard gives the same reading on all three. [Preparation, ordinary bond-energy calibration and reversals](../../guard_reconstruction/JOINT_EXTERIOR.md)

| Reservoir degree | Load energy change | Exchange energy change | Electric energy change | Total material work |
| --- | ---: | ---: | ---: | ---: |
| 1 | +16 | +½ | 0 | +16½ |
| 2 | +8 | 0 | 0 | +8 |
| 3 | 0 | −½ | 0 | −½ |

For each tour, both endpoint stock readings and all touched bonds were replayed from the pinned birth preparation and native exchange terms. There are sixteen Born branches at fixed birth orientations. Each gives precisely one initial vacant reservoir and the same final vacant guard. The reconstruction repeats on both Level 202 cuts and the complete Level 2 sphere. We cross-checked the two material energies against the original preparation receipt and summed its signed work strokes independently. The two runs share their native kernel. [Code](balance.py) · [Release, run manifests and input digests](result.json)

## Two different ensembles with identical material budgets

For an arm tag sampled with probabilities $(p,q,r)$ over the rows of the table, the matched work is $(33/2)p+8q-r/2$. Requiring it to vanish together with $p+q+r=1$ fixes the two energy changes to $16p+8q=8/17$ and $(p-r)/2=-8/17$. There is still a choice of tag distribution. Compare the two endpoints of this family.

| Arm probabilities, degrees 1, 2, 3 | Load change | Exchange change | Entropy of the shared vacancy-location report, before → after |
| --- | ---: | ---: | ---: |
| $(0,1/17,16/17)$ | +8/17 | −8/17 | 0.2237180761 → 0 nats |
| $(1/34,0,33/34)$ | +8/17 | −8/17 | 0.1326914208 → 0 nats |

The probabilities are prescribed and the expectations calculated by enumeration. To read the entropy, the reservoirs and guard compare which address holds the vacancy. Initially the address recovers the arm tag. After the tour every arm reports the guard. An observer who retains both the controller's tag and the address reads the same joint Shannon entropy before and after. A fixed rescaling of the vacancy-location entropy therefore cannot represent these material work changes with a nonzero coefficient. In applying the OPH entropy–area theorem, identify the actual regional reader, selected reference, proper geometry and modular stress. The preparation label remains available to the controller.

This distinction survives a first-order stationarity test. Start at the full-support mix $(p,q,r)=(1,2,65)/68$. Change the three probabilities by $(t,-2t,t)$. Both material-energy changes stay fixed. The initial vacancy-location entropy has derivative $\ln(q^2/pr)=\ln(4/65)$ per unit change of $t$, and the final location entropy has derivative zero. Thus the entropy *change across the tour* has derivative $\ln(65/4)$ while the measured work has derivative zero. The replay checks preparations on both sides of the midpoint. This excludes identifying the single vacancy-location entropy response with the complete material-energy variation here. It identifies the exact term any additional regional or boundary record must supply if a proposed first-law comparison uses this reader. [Formal entropy derivative](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)

The two energy readings can be checked separately on fresh copies. Raising only the load meter's gain by one eighth gives **+1/17** unit of contrast. Raising only the exchange gain by one eighth gives **−1/17**. Raising both leaves **zero**. These are recalculated meter settings on identical preparations. Their response to a physical length strain needs its own calibration. [Original independent work dials](../../guard_reconstruction/README.md)

## From a local comparison to predicted gravity

Use a common rest frame and a matched, weak, stationary geometry. In ordinary source-energy units write $A$ for the mass inferred from exterior flux and $W$ for the measured complete material work. Let $U$ be uncovered support or actuator energy, $B$ the boundary traction moment, $D$ the bulk force-balance residual, and $F$ the gravitational field-equation residual converted to the same units. The finite static mass-flux theorem then gives

$$ A-W=U+B-D+F. $$

Bounds on the magnitudes of the four corrections add. On the degree-3 arm a total bound **strictly below ½** proves a negative *difference from that arm's blank*. At ½ the zero difference remains possible. Closing the material ledger by itself bounds none of the missing geometric or unrecorded support terms. A freely hopping vacancy escapes the compact six-owner region, so stationary support and its contribution must be included or its observation window justified. [Finite virial and flux derivation](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) · [Measured compact-source obstruction](../../guard_reconstruction/JOINT_EXTERIOR.md)

A second test applies when the independent static response is linear in the two measured energies on these preparations, with common coefficients $a,b$ across arms and a bound $\epsilon$ on the combined residuals and measurement errors. The energy-neutral comparison predicts an exterior difference $Y=(8/17)(a-b)+e$, $|e|\le\epsilon$. Thus $|a-b|\le(17/8)(|Y|+\epsilon)$. A resolved nonzero $Y$ with the complete residual bound challenges equal gravitational weighting. An ordinary pure-load calibration and one exact balanced null suffice to establish a common gravitational weight on **this two-dimensional response space**. The two mixtures test whether that prediction changes with the vacancy-location entropy. Keeping geometry, source coverage, supports, rest conditions and background sufficiently matched across the arms is essential. A source or detector term unconstrained by these two energies requires its own measurement. [Proofs](../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean) · [Stress premise in the OPH gravity paper](../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2385)

The new result closes preparation and sector calibration of the two balanced controls in exchange units. The physical stress and area response on this enclosure, and the independent native gravity reading, remain open.

From the research checkout with the current release mounted:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -m model.candidate_laws.reciprocal_seam.openwave.row_26.mass_gravity.stress.balance
(cd Lean && lake env lean ObserverPatchHolography/EinsteinBranch/SourceWeighing.lean)
~~~
