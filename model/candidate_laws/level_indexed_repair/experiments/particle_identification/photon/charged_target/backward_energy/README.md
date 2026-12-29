# How much energy can return along the same optical contact?

**If an observer identifies one electron initially at rest and light reverses at that target, at most 255.5 keV can return directly backward from an otherwise isolated interaction.** The OW-02 anchor of 511 keV fixes this ceiling without specifying the energy of the incoming beam. The Level 202 archive supplies two same-contact returns and matched controls. A proper optical direction, an initially resting electron, the participating guide's momentum budget and a physical energy measurement remain to be established. This is a conditional prediction for a repeat of the experiment. [Original optical run](../README.md) · [Explicit finite bound](BackwardBudget.lean)

### What the two observers can check (2a, 2b)

Source 1940 pays for an incoming signal through either of two final stations. Target 32676884 receives the grant and makes its next ordinary payment. For each sense of the source circulation the following two paths really occur. The door words give the target's first science receipt followed by its issue, at the same local receipt credit.

| Last station before the target | Next payee after the target | Target's science words | Target's ternary reading before arrival / after issue |
|---:|---:|---|---|
| 32676979 | 32676979 | 05 00 | +1 / −1 |
| 32676891 | 32676891 | 04 02 | 0 / +1 |

The returning payment increases the last station's holdings from one to two. The target returns to one holding. A local substitute at the last station reproduces the target's exact words, holdings and ternary response. Leaving the shutter closed keeps the optical face signal and removes the target's response. Both stations' books establish which contact was used twice. A reversal of the physical direction of light also requires a calibrated reciprocal path in the measuring frame. The ternary readings change even on the substitute trials and do not identify the same physical electron before and after scatter. [Original held books](../held.json.gz) · [Independent checks of the four returns](read.py)

### The bound and its uncertainties

Choose the incident direction as the longitudinal axis in one laboratory frame. Form the additive component $q=E-cp_\parallel$. A forward null beam contributes zero, however large its energy. The initial electron at rest contributes $m=511$ keV. Every outgoing future-directed causal product has $q\ge0$. Directly backward light of total energy $F$ consumes $2F$ of this budget, hence **$2F\le m$**. If a massive product remains, its contribution is positive and the inequality is strict. The ceiling also applies to several returned photons combined, and allows unobserved radiation, fragmentation and internal excitation.

For a partly resolved backward cone, let $C$ be an independently established lower bound on the cosine of the angular miss from exact reversal for every accepted ray, with $1+C>0$. Let $M$ bound the initial target's $q$ in this frame and let $B$ bound the combined $q$ of the incident beam and the **net input** from the support and other sources. Count terms on one control volume and time window, with each contribution entered once. The outgoing light consumes at least $(1+C)F$ and the remaining outgoing budget is nonnegative. Thus

$$ F\le\frac{M+B}{1+C}. $$

A bound on the support's energy alone does not bound $B$; a heavy support can take substantial forward momentum at little energy cost. An angular spread in the incident beam also matters. With measured energy at most $E_{\max}$ and directions within angle $\alpha$ of the axis, its contribution is at most $E_{\max}(1-\cos\alpha)$. A moving target needs a bound on $E_{\rm target}-cp_{\parallel,\rm target}$ rather than its rest energy alone. The coverage and energy calibration of a detector can be bounded on the accepted rays. A lower bound on detected energy can falsify the ceiling even if the detector misses other outgoing radiation.

**Held detector test.** Suppose a calibrated return detector establishes $C\ge0.99$, the initial target gives $M\le511$ keV, and independent guide and beam tests give $B\le2$ keV. The return energy must then be at most **51300/199 ≈ 257.79 keV**. A measured lower limit of **258 keV** violates the budget by at least **0.42 keV** in $q$. These numbers specify a test; the mounted price and charge readers supply none of those physical energy limits. A low-energy return passing the ceiling alone would leave many possible masses.

An exclusive elastic event gives a sharper positive prediction. For a stationary target that keeps its rest mass and independently measured, exactly reversed null rays with no other exchange, the [recoil identity](../../../joint/Recoil.lean) gives $1/F-1/E=2/m$. If the incoming energy is independently measured as 200 keV, the held returning energy must be **102200/911 ≈ 112.18 keV**, before propagating measurement errors. Reading one identical positive energy from each of the two observed one-unit transfers would violate this identity. The target's work and charge books do not yet supply a spectral measurement of either leg.

Run `python3 -IBS read.py` to verify the histories and exact thresholds. From RER's `Lean/` directory run `lake env lean /absolute/path/to/BackwardBudget.lean`.
