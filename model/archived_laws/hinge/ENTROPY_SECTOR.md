# How much does a Hinge repair leave open outside?

[Hinge](README.md) · [Requirements](../../candidate_laws/REQUIREMENTS.md) · [Detector](entropy_sector.py) · [Tests](test_entropy_sector.py) · [All twelve trials](records/entropy_sector.json)

Hinge is a candidate. The final law has not been found.

**Two repairs can give packet strength 208 or 210 at the same total of 64 local writes**, counting both ends of every link. Four other cells, each reading a single first mean, distinguish how many choices the release count at 0 leaves open. The mean logarithm of this multiplicity cancels the entropy change to first order at the uniform reference. The comparison keeps every cell's mean signed history fixed. Proper volume and the area represented by a bit remain uncalibrated.

## 1 · Releasing exactly two repairs

Use the Level 0 screen, its default tree rooted at corner 0, and the cell indices of `Screen(0)`. The two panels use new controlled openings. For each settled chart obtained from seeds 321 and 881 separately, flip any two of the four links (0,1), (0,2), (7,5), (7,6) in a fresh opening. Write their reversal bits as a,b,c,d. [Tree settlement](law.py) reverses those links and returns to that chart. Every tree edge separates a subtree, whose vote product changes precisely when that edge was flipped. Each of the six openings is therefore legal and unique given the chart and reversals. The uniform panel is also their conditional distribution under independent fair opening signs given this chart and event. No frequencies of simulator seeds are inferred.

Take the count launch as each receiver's ordinal zero. Compare their own arrivals using the known sender correspondence. Report collection and physical time calibration are separate questions. The signed checks play no role.

## 2a · Independent readings

Home 0 reads X = a+b from its count minus three. Homes 3,8,9,11 read the bits a,b,c,d respectively. At each of these receivers only one of its three senders can have count four. Its first raw integer mean is a signed sum of the three sender counts. The mean is indivisible by three exactly when the varying sender has count four. These receivers use no sign history from 0.

The squared packet strength E is the sum of all received squares divided by 3·9ᵗ at each local ordinal t. The three replies at each cell have nine times the incoming sum of squares before normalization, by expanding the rule. Dividing by three reports the mean squared amplitude per cell summed over cells. The signed routing preserves the total. The twenty launch counts q give E = Σq² = 208 + 2(X−1)². This also follows from two late rounds of means alone. Write sᵢⱼ for the settled sign at i facing j. For raw means m the opposite signs give

    mᵢ(t+2) = 9mᵢ(t) − 2 Σⱼ sᵢⱼ mⱼ(t+1).

Substitute the reply rule twice and average the three lanes. The test starts the inverse at ordinals 7 and 8 and recovers all launch counts exactly. It independently checks every local square balance through ordinal 8.

## 2b · A ceiling and a failed alternative

Compare the exterior bits within each pair. Let B = [a≠b]+[c≠d]. The brackets count one for true.

| X | Distinct exterior strings | B | E |
|---|---:|---:|---:|
| 0 | 1 | 0 | 210 |
| 1 | 4 | 2 | 208 |
| 2 | 1 | 0 | 210 |

Each unequal pair supplies one free choice at fixed X. Thus the measured exterior multiplicity is 2^B. With τ = (1,4,1)/6, every inside distribution p obeys the [spacetime paper’s joint-record bound](../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2221-L2237) exactly,

    H(p) + ln(2) ⟨B⟩ₚ = ln(6) − D(p‖τ).

The uniform panel reaches the ceiling, with entropy in nats. On any differentiable two-sided path through τ the first variation vanishes. This result covers every reweighting on this support, because B is constant within each X. Along p(t) = τ + t(1/2,−1,1/2) distribute each bin uniformly. Every bit keeps mean 1/2. Linearity at fixed chart keeps all signed packet means fixed indefinitely. The test compares every lane through ordinal 8 at t = ±1/12 and 0. The derivatives of ⟨E⟩, ⟨B⟩ and H are 2, −2 and 2 ln 2. Pairing across the two centers instead gives [a≠c]+[b≠d] with derivative +1. This proposed boundary gives a nonzero residual of 3 ln 2. A count of all fixed exterior links also fails.

The measurement algebra matters. Retaining **both** local reversal bits (a,b) at release gives multiplicities (1,2,2,1) in binary order. Receivers 9 and 11 alone see the remaining choices. Here Bₗ = [c≠d] = (210−E)/2 and the same ceiling holds with τₗ = (1,2,2,1)/6. Retaining c from the first ordinary arrival at 0 as well determines d. All six full records then have multiplicity one. This is a check against attributing the release entropy to the complete later journal.

## 2a · First law and a preparation control

At its first arrival home 0 also reads Y = a+c, by counting the magnitude-four normalized packets from 1 and 5. Under uniformity within each X, the conditional rows for Y are (0,1,0), (1/4,1/2,1/4), (0,1,0). This matrix M preserves τ by detailed balance. Since −ln τ = ln(2) E + ln(6) − 210 ln(2), the exact first law reads

    H(p) − H(τ) = ln(2)(⟨E⟩ₚ − ⟨E⟩τ) − D(p‖τ).

A stronger test retains the first bit. The comparison (a,b) → (a,c) preserves a in each trial. Uniform choices of (c,d) given (a,b) make the comparison matrix reversible for every faithful reference τν(a,b) = ν(a)·2^[a≠b]/3, where ν assigns the two a values positive masses summing to one. Exchange b and c to prove reversibility. For the measured contrast C(i,j) = (i+j−1)²,

    −ln τν(a,b) = ln(2) C(a,b) + ln(3/(2ν(a))).

The second term is conserved pointwise, even with unequal masses. This supplies the hypotheses of [the finite first law](../../../Lean/Thermodynamics/CapFirstLaw.lean#L56) and [the central conservation inequality](../../../Lean/Thermodynamics/CapFirstLaw.lean#L96), with 2π times the generator equal to ln(2) C. Thus ln(2) Δ⟨C⟩ ≤ ΔH on this reduced comparison. The analogous three-bin inequality compares twice this coefficient times the squared contrast before and after regrouping. Only the input contrast calibrates the conserved total E. The output uses a different pair of lanes.

Give the openings ab,ac,ad,bc,bd,cd weights (8,4,12,12,4,8)/48. The X distribution, E, B and all mean signed histories stay fixed. Y now has distribution (1,10,1)/12. The three-bin inequality at the old reference fails by 0.07042843 nats because the conditional preparation changed. The measured comparison requires that premise. For example, starting in bin zero, M gives the middle bin with certainty, while M² gives probabilities (1/4,1/2,1/4). There is no autonomous resampling, physical reset or work measurement in this proof.

**Scope.** OPH-12 has a finite measured contrast and central split. OPH-15 has a record ceiling and exact cancellation on the stated domain. Identifying this boundary with area at fixed measured proper volume, tying the contrast to independent heat or work, and selecting which records define the physical region remain open. The two coefficients already show why the physical choice of retained readings matters. No general quadratic relation for larger regions follows.

From the repository root run

```sh
python -m pytest -q model/archived_laws/hinge/test_entropy_sector.py
python -m model.candidate_laws.hinge.entropy_sector
```

The second command prints the JSON record. The tests check the delivered words, recovered counts and comparison matrices by integer or rational arithmetic. The numerical entropy checks use floating point.
