# Hush

[The law](SPEC.md) · [Premises](SCORECARD.md) · [Numbers](results.json) · [Observers' analysis](observers.py) · [Tests](test_hush.py)

**On a settled Hush sphere the coin journals of the corners describe a quiet 2+1D massless field.** Observers of one patch read the speed of light, the normalization of the commutator and a zero temperature from their own records. Two other field states, read with the same coins, fail the same readings.

Level 4, patch 0. The readings are smooth: Gaussian bumps 1.5 hops wide around 19 centres, with centre pairs pooled by distance up to 3 hops and lags of 1 to 24 steps of the corners' own counts. Field coins give the symmetric part of the two-time function (even lags) and kick coins its commutator (odd lags). One fit of the continuum field to both gives a speed, a field amplitude a_S and a kick amplitude a_D. The quiet state has a_S = a_D; a uniform occupation n gives a_S/a_D = 1 + 2n. A temperature Θ (per hop) is fitted as an alternative. D counts dwells of 5895 steps.

| Field state read with the same coins | D | Speed (hops per step) | a_S | a_D | Occupation n | Θ | χ²/dof |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Hush, settled** | 10¹¹ | 0.4037 ± 0.0028 | 1.052 ± 0.021 | 1.033 ± 0.018 | 0.009 ± 0.013 | 0.000 | 1.01 |
| Exact quiet state | 10¹¹ | 0.4081 ± 0.0029 | 1.035 ± 0.021 | 1.047 ± 0.018 | −0.006 ± 0.013 | 0.02 ± 0.14 | 1.02 |
| Memory off | 10¹¹ | 0.3912 ± 0.0026 | 1.129 ± 0.021 | 1.008 ± 0.018 | 0.060 ± 0.014 | 0.194 ± 0.015 | 1.89 |
| Local damping | 10¹¹ | 0.3914 ± 0.0026 | 1.125 ± 0.021 | 1.017 ± 0.018 | 0.053 ± 0.014 | 0.159 ± 0.014 | 1.56 |
| **Hush, settled** | 10¹³ | 0.4043 ± 0.0003 | 1.0388 ± 0.0021 | 1.0139 ± 0.0018 | 0.0122 ± 0.0013 | 0.0001 | 5.57 |
| Exact quiet state | 10¹³ | 0.4045 ± 0.0003 | 1.0190 ± 0.0021 | 1.0143 ± 0.0018 | 0.0023 ± 0.0013 | 0.0000 | 5.52 |
| Memory off | 10¹³ | 0.3945 ± 0.0003 | 1.1401 ± 0.0021 | 0.9991 ± 0.0018 | 0.0706 ± 0.0014 | 0.188 ± 0.002 | 88.4 |
| Local damping | 10¹³ | 0.3930 ± 0.0003 | 1.1295 ± 0.0021 | 1.0018 ± 0.0018 | 0.0638 ± 0.0014 | 0.174 ± 0.001 | 56.9 |

The step of the law moves at 0.4082 hops per step at long wavelengths. Its coins add n = 0.0101 to every mode.

## What the records show

**1 · Substrate.** At rest the matter writes nothing. The memory takes the field to its quiet state: on Level 4 it leaves 6 × 10⁻⁵ quanta per mode on average. The coins add 0.0101 to every mode, the same for every mode. On Level 3 the sealed banks hold 10⁻⁵ to 10⁻⁴ quanta per mode per dwell, and they are never read.

**2a · Observer measurements.** At D = 10¹¹ dwells, 2.9 × 10¹⁴ coin pairs of each kind per corner pair and lag, the records of the law fit the quiet continuum field (χ²/dof 1.01). They give the speed 0.4037 ± 0.0028 against the step's 0.4082, a kick amplitude of 1.03 ± 0.02 and no temperature. The two other states show temperatures of 0.16 and 0.19 per hop, more than eleven standard deviations from zero, and occupations of 0.05 to 0.06. A hundred times more records resolve the details.

- **The occupation the coins add.** The law reads n = 0.0122 ± 0.0013 and the exact quiet state 0.0023 ± 0.0013 with the same template. Their difference, 0.0099 ± 0.0018, is the coin occupation 0.0101.
- **The lattice.** At 1.5 hops the law and the exact quiet state alike read 0.4045 and lie 1 % below the long-wave speed, with χ²/dof 5.5 against the flat continuum. At 2 hops the field coins alone read 0.4159 ± 0.0026 for the law and 0.4167 ± 0.0027 for the quiet state. On Level 3 the patch is too small at 1.5 hops: the same reading gives 0.456 for both. The offset is shared with the exact quiet state at every level, and it shrinks from Level 3 to Level 4.
- **Isotropy and homogeneity.** Speeds along three directions agree to 0.0007 (0.4048, 0.4041 and 0.4045 ± 0.0003). The two halves of the patch read 0.4030 ± 0.0004 and 0.4048 ± 0.0003, a difference the exact quiet state shows as well (0.4036 and 0.4049).

**2a → 2b · The chain to the static de Sitter patch.** The [spacetime paper](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex) builds the observer's 3+1D view from the quiet field on patches of the screen. Hush supplies its first premise from records and proves the second.

| Link | Statement | On Hush |
| --- | --- | --- |
| Quiet 2+1D field on a patch | the patch field of the screen | measured on coin records, Level 4, 1.5 and 2 hops |
| Gaussian state | the kicks add a fourth cumulant | bounded: 7.7 × 10⁻¹² per pair average |
| Two readings α, β | [Lemma two-readings](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1044) | theorem on the two rows above |
| A third direction | [Theorem normal-translation](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1114) | theorem |
| Two currents per bearing | [Lemma two-currents](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1441) | theorem, band-limited on a finite patch |
| Bearings and the delay convention | the sky instrument | supplied, as in the paper |
| Three comparisons | [Proposition inside-sky](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1996) (i) to (iii) | read on the records inside the Level 4 band: the halves agree to 0.5 %, no temperature or mass sets a scale, and light is isotropic to 0.2 % |
| Static de Sitter patch | Proposition inside-sky | follows from the rows above in the limit |
| Fifteen correlations on six cuts | [Proposition cut-six](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1964) | needs a band of about 30 in wavenumber on many patches, near Level 10 |

The second comparison asks that ordered readings at the centre keep their form under a common dilation of the delays. A quiet massless field has no scale, and that is what the records show: no temperature (Θ = 0.0001) and one shell of frequencies. A thermal field fails the comparison, and so do the two other states. The direct test of the six cuts lies beyond the small spheres. The chain carries its conclusion from the measured premises.

## The record budget

Each coin leans by about 10⁻⁶, so the averages need many coins. At Level 4, 10¹¹ dwells are 5.9 × 10¹⁴ steps of every corner, and they separate the law from both other states by more than eight standard deviations. A four-coin average leans by about 10⁻¹¹. A direct check of the Wick rule, which the Gaussian bound replaces, needs roughly 10¹⁶ dwells.

The analysis computes each pair average from the settled state and adds the sampling error of the stated number of coin pairs. It draws no individual coin outcomes. The [tests](test_hush.py) check the coin identities on single modes in Fock space.

## Open

- **Level 5.** A third level would show the lattice offset shrinking at fixed smoothing.
- **Matter.** Hush keeps the fair repair of the reciprocal seam law with its charge table and port service. Its gauge premises are those of that law.
- **Memory size.** Every corner's bank is finite on each level, but it grows with the sphere: 518 qubits on Level 3 and 1033 on Level 4.
- **A clock beside the field.** The speed is in steps of the corners' own counts. A rate calibrated without the field and a returned signal that tells flat from de Sitter geometry are not yet read.
