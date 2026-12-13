# Can the observers weigh a moving excitation?

**They can infer a kinetic coefficient on this path. They cannot determine a rest energy from these records.** A uniform change in the energy of one neutral upper changes none of the observations. An attempted inference from three wavelengths also fails for the simplest relativistic dispersion using the link ruler.

[Four settings](recoil.py) · [Computed readings](recoil.json) · [Independent tests](test_recoil.py) · [Two complete sources](PRICE.md) · [Earlier effective action](../../research/observer_clock/ACTION.md)

## What the holders compare

Use the 457 named [enrolled holders](../local_energy/binding.json) in path order from 1557807087. Give them **one** neutral upper (label 4), otherwise vacancies, zero electric readings and fixed exterior. The two labels have equal charge. Each holder measures occupancy locally at the end. The [charge-only instrument](../local_energy/NEUTRAL.md) needs an additional reference to tell the two labels apart. The archive supplies the contacts. These observations are predictions on prepared copies.

Supply a coherent spatial mode v, orthogonal to the uniform reference u. At release use (u + z v)/√2 with z = 1, −1, i or −i. Stop on the seventh matched continuing record of each participant, waits included. One sweep visits each link once. If the measured address frequencies are p(z), form the vector

    R = √N [p(1) − p(−1) − i(p(i) − p(−i))]/2.

The uniform reference is unchanged under each exchange. Expanding the four squares gives R = Uv relative to that reference. Thus the mode test checks **all addresses** against the same multiplier and infers the phase difference as −arg(v†R). A known input phase and coherent preparation are required. This recovery works for any supplied orthogonal v. Its result is computed from the detector probabilities, independently of whether v returns to itself. With frozen transport all phase differences vanish. At error ε per probability the norm error is at most √2 Nε, hence the angle error for a unit multiplier is at most arcsin(√2 Nε) when its argument is below one. No experimental resolution is presumed.

## Why the frequencies have this form

Write dⱼ for the difference of consecutive site unit vectors on edge j, j = 1,…,N−1. Every possible branch has zero field. From the [specified gate](../../SPEC.md#the-local-comparison) a visit applies I − b dⱼdⱼᵀ, b = (1−exp(−2ig))/2, g = π/4. For a sweep mode with multiplier λ ≠ 1 let qⱼ be the difference just before the visit. Earlier neighbouring updates add b times their q. Therefore

    (1−λ)v = b Σ dⱼ qⱼ
    qⱼ = dⱼᵀv + b Σ earlier adjacent q
    Σ later adjacent q + λ Σ earlier adjacent q = [(2b−1+λ)/b] qⱼ.

Set h₁ = 0. Increase h by one to the next edge if visited later and decrease by one otherwise. For λ = exp(−iE), take qⱼ proportional to exp(−iE hⱼ/2) sin(jk), with both end values zero. Both neighbours in the last equation acquire the same factor √λ after division by the local phase. This gives

    k = jπ/N,   j = 1,…,N−1
    cos k = sin(g−E/2)/sin g
    E = 2g − 2 arcsin(sin g cos k).

Conversely the first equation constructs v and the recurrence ensures the prescribed differences at each visit by induction. The N−1 distinct phases on this branch and the uniform mode exhaust the one-upper space. **Permuting the visits changes the modes but preserves these phases per sweep.** Adding waits changes the conversion to local counts. Frequencies are determined modulo 2π per sweep. The displayed branch continues from zero.

The full path calculation checks all 456 nonuniform modes by direct forward updates and all four terminal settings. The separate test uses [Sector](../../dynamics.py) on every ordering through five sites and two longer prefixes. Removing the motion yields zero phase within roundoff.

## Kinetic inference and its limits

Define the ruler as one path spacing, action in phase units, and frequency in radians per matched count. For small k the indicated branch gives

    E = arcsin(sin² k) = k² − k⁴/3 + 19 k⁶/90 + O(k⁸)
    E/7 ≈ k²/(2 m_path),       m_path = 7/2.

This is curvature of a mode band, in counts per squared link. The finite first mode gives E = .000047256386 and 7k²/(2E) = 3.500055. The expansion describes the interpolation through long paths with the same count convention. Standing waves in a bounded path give a mode number. Identifying k with momentum in a reconstructed region and matching that region's signal speed would be additional work.

Could the kinetic measurement already fix a rest phase M? Test E(E+2M) = c²k² on the same branch, using a constant conversion of wave number to momentum. Use two modes to solve for M and c², and leave the third out of those equations. This is an exploratory consistency check with the source known.

| Mode | Relative phase per sweep | Role |
|---|---:|---|
| 76 | .251656297 | calibration |
| 114 | .521615451 | calibration |
| 152 | .845062989 | comparison |

The solution M = 1.45241691 and c² = 2.91016562 predicts .846912847. At ±10⁻⁶ radian on each phase, interval arithmetic still separates prediction and reading by more than .0015. This tolerance would follow from ε = 10⁻⁹ and exact preparation. The analytic expansion gives the same diagnosis. The first two coefficients would require M = 3/2 and c² = 3, with sixth-order coefficient 20/90 instead of 19/90. A low-frequency approximation remains possible. This check concerns one release sector and one ruler.

Finally add any cost a per upper per count as an **inference control**. Each alternative acquires exp(−7ia), including the reference. Every reported probability stays fixed. Even an arbitrarily accurate estimate of the curvature above leaves this cost free. A comparison that actually converts the excitation into a separately calibrated channel with all work accounted for, or an independently established mass relation on the reconstructed geometry, could lift that ambiguity. Neither a zero of the generator nor a fitted offset supplies it. The [two nines](../row_15/README.md) also require their own identity and companion checks.

Run the [common replay](README.md#replay) with `recoil`. Level 202 manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`.
