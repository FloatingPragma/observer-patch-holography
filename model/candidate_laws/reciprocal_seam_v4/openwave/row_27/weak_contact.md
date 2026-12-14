# Can a weak mark check the ruler before the earlier contacts disturb the source?

**Yes. One binary reading and one comparison recover each exchange probability on separate fresh copies.** All four are 1/2 on both releases. If an areal radius tracked a fixed sum of short exchange angles, its ratio would exceed .9976 at the stated resolution. The proposed coding area with zero offset requires .990175.

[Calculation](weak_contact.py) · [Joint rates](weak_contact.json) · [Checks](test_weak_contact.py) · [Endpoint returns](contact_ruler.md) · [Separate radial survey hypotheses](../row_26/paired_shells.md)

## 2a · The earliest visit to each link

Use releases A and B of the [enclosed-mass comparison](../row_26/contrast_mass.md) on 291–290–481–483–480. These are simulated follow-ups to Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. At the first scheduled visit of one link, one holder marks one shared colour. The other reads the same binary sign immediately before the visit or one continuing record later, using separate trials. Mark at 290, 290, 481 or 483 for links 1 through 4 respectively. For links 2 and 4 the first layer proceeds untouched. No earlier read, injection or stock replacement is needed.

Write Z = +1 on that colour and −1 otherwise. The supplied meter has operations Mₛ = (I+s εZ)/√(2+2ε²) for answers s = ±1. Test both a sharp question ε=1 and a weak one ε=.002. The angles, meter, chart and alignment are calibrated. Retain every trial. Write g = 2ε/(1+ε²) and C = (2 Pr[same]−1)/g. Summing the outcomes with signs gives the expectation of half the anticommutator of the first sign with the second sign pulled back to the first reading. Thus for exchange angle θ and p = sin²θ,

    C₀ = ⟨ZᵢZⱼ⟩,    C₁ = (1−p) C₀+p,    p = (C₁−C₀)/(1−C₀).

Indeed the swap S exchanges Zᵢ and Zⱼ, so {Zᵢ,[S,Zⱼ]} = 0. The term involving interference vanishes identically, including with correlated spectators. An initial C₀=1 would hide the strength.

Here C₀ ≈ .184082636 and C₁ ≈ .592041318 on every link in both preparations. At ε=.002 the raw agreements are .500368164 and .501184078. Sum the two sign contributions in each column after dividing by 10¹². The sharp readings give the same inferred p.

**Back action.** Summing the mark outcomes gives a mixture of the original input and its conjugate by Z, the latter with weight ε²/(1+ε²) below .000004 for the weak mark. This bounds changes in any later unconditional event probability under fixed subsequent operations. For either individual weak outcome the computed change in the full coding quantity χ below, immediately after marking, is less than .00000056 nats on each preparation. This numerical check evaluates the same entropy expression on the normalized branch. It does not establish that the physical geometry is insensitive to the meter. The sign identity includes the mark's disturbance exactly for the specified gate.

## 2b · Which radius hypothesis fails?

For endpoint 291 the [coding calculation](../row_26/phase_capacity.json) gives χ = log 3 + H(other four) − H(all) in nats. The independent calculation here gives χ_A = .1643108011 and χ_B = .1610978504. Suppose η4πR² = χ + b with common η > 0 and additive b ≥ 0. Then R_B/R_A = √[(χ_B+b)/(χ_A+b)]. At b=0 the ratio is .99017468.

Test a separate hypothesis that R is proportional to a nonzero fixed nonnegative sum of the contact exposures t = 4 asin(√p)/π, on the short branch 0 ≤ θ ≤ π/2. This tests an **areal** ruler directly. A sum measuring only proper radial length needs independent conversion to area.

With absolute error u per raw agreement, including calibration and numerical errors, put δ = 2u/g. About the displayed model predictions,

    |p−1/2| ≤ 1.5δ/(.8159−δ) = d,    |t−1| ≤ 2 asin(2d)/π.

The ratio of the sums is at least (1−max|t−1|)/(1+max|t−1|). With the weak meter and u=10⁻⁶ this exceeds .9976, requiring b > .50 nats. At u=10⁻⁸ it exceeds .999976, requiring b > 66 nats. These are required resolutions with the stated coding calibration. As a sensitivity check change the first exchange angle in B by the zero-offset radius factor. The weak agreement after the contact falls by .00001259. That change would be resolved even at the looser tolerance.

There is also a purely spatial check. If the two balls have equal proper volume and .99 ≤ dr/dℓ ≤ 1 throughout both, each volume lies between 4πR³/3 and 4πR³/(3·.99), so the ratio is at least .99^(1/3) > .9966. This separately excludes the zero-offset example on those premises.

No assignment of χ to proper area follows from the communication test. No clock lapse or identification of an exchange with a proper length is assumed by the sign measurement itself.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$p.weak_contact"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_weak_contact"
~~~
