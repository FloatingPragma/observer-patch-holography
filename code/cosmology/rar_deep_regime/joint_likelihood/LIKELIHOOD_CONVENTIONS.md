# Joint SPARC rotation-curve and BTFR penalized-profile objective

[`joint_rar_likelihood.py`](joint_rar_likelihood.py) produces the
[schema v3 receipt](runtime/joint_likelihood_fixed_frame_receipt.json).
The [independent verifier](verify_joint_likelihood_independent.py) checks
its exact SHA-256 and repeats the calculation from the snapshot. Across
math libraries, fitted values and derived statistics can differ by up to
one part in a trillion in this comparison. There is no absolute tolerance.
The declared settings, counts, flags and verdicts must agree exactly.
[Tests](test_joint_rar_likelihood.py) check both replay and rejection of
altered evidence.

The former `runtime/joint_likelihood_receipt.json` (schema v2) remains
byte-preserved as historical evidence. It used an inclination-dependent data
measure without the matching Jacobian and must not supply current fit or
contour values. Its SHA-256 is
`6c74e6777b0b4752ec173c364907dfafba02a3669741af5421d098aac14d088b`;
the producer and verifier at Git commit
`9582fdc384b8613a640f83c67571ab638b0899e0` replay that historical objective.
The corrected receipt identifies this predecessor under `superseded_receipt`.
On the same deep f=0.1 sample at rho=0.4, the grid minimum changes from
5.8210e-11 to 7.4989e-11 m/s^2 (+0.110 dex, about 29%). The reference sets
previously reported as disconnected are connected after correction; every
paired interval still contains zero. These remain uncalibrated diagnostics.
To keep the published receipt intact, write the replay to a separate file.
The independent verifier reads the published receipt.

```sh
python3 code/cosmology/rar_deep_regime/joint_likelihood/joint_rar_likelihood.py --output replay.json
python3 code/cosmology/rar_deep_regime/joint_likelihood/verify_joint_likelihood_independent.py
```

Scope of the word "joint" in the title: the two channels share one set of
profiled nuisance values and are resampled jointly in the paired bootstrap;
the data term itself is the per-point rotation-curve likelihood,
and no combined two-channel likelihood over both data channels is formed.
The BTFR channel enters as a matched estimator compared through the paired
bootstrap.

Status vocabulary: **declared** (an analysis convention recorded in the
receipt; this seen-data postdiction has no custody evidence that the choice
predated exposure to results), **catalogue-supplied**
(taken per galaxy or per point from the committed SPARC snapshot),
**open** (a needed construction that does not exist here; the receipt says
so).

## Data

| Choice | Value | Status |
| --- | --- | --- |
| Snapshot | `../data/table1.dat`, `../data/table2.dat`, CDS J/AJ/152/157, pinned by sha256 in the receipt | catalogue-supplied |
| Point cuts | quality <= 2, catalogue inclination >= 30 deg, v_obs > 0, e_Vobs > 0, e_Vobs/v_obs <= 0.10, g_bar_cat > 0 | declared (the committed standard cuts) |
| Retained sample | 2700 points in 149 galaxies; 0 points excluded for nonpositive e_Vobs | consequence of the cuts |
| Deep subsets | g_bar_cat < f * 1.2e-10 m/s^2, f in {0.3, 0.1}, fixed before fitting at catalogue nuisance values; nuisance shifts do not re-select points | declared; the reference scale is a comparison-only import, never an OPH output |
| Outermost point | largest radius among the retained points of each galaxy | declared |

## Model

| Choice | Value | Status |
| --- | --- | --- |
| Acceleration law | g_model = g_bar + sqrt(g_bar a0), the deep-regime candidate profile of the dark-matter paper | declared candidate; the source does not fix a0 |
| Velocity form | v_model^2(r) = d [v_bar_cat^2(r) + sqrt(v_bar_cat^2(r) a0 r_cat)] at r = d r_cat | derived from the law plus the distance scaling below |
| Baryonic speed | v_bar_cat^2 = v_gas\|v_gas\| + Upsilon_d v_disk\|v_disk\| + 0.7 v_bul\|v_bul\| (signed gas, catalogue components at unit mass-to-light) | declared, the committed convention |
| Distance scaling | r = d r_cat (fixed angular sizes); M proportional to D^2 (photometry), so v_bar^2 and the anomalous term both scale as d; table-1 masses scale as d^2 | re-derived in the module docstring |
| Inclination scaling | v_obs(i) = v_obs_cat sin(i_cat)/sin(i), e_Vobs scaled by the same factor; differential form dv/v = -cot(i) di | re-derived in the module docstring |
| Full-sample row | the same law applied to all retained points is the additive all-gradient extension; its misfit bears on that extension submodel only | declared scope |

## Error model and covariance

| Choice | Value | Status |
| --- | --- | --- |
| Per-point error | Gaussian in the fixed catalogue velocity frame: mean = v_model sin(i)/sin(i_cat), sigma = e_Vobs; the corrected-velocity density Jacobian cancels its 2 n ln s(i) normalization term | declared; e_Vobs is catalogue-supplied |
| Intra-galaxy covariance | equal-correlation block R = (1-rho) I + rho J per galaxy, closed-form quadratic form | declared family |
| rho treatment | scanned over the fixed grid {0.0, 0.2, 0.4, 0.6}; the a0 interval is reported at every rho; no single rho is selected | declared scan; the calibration of rho is **open** |
| Not propagated | luminosity and HI-mass measurement errors, stellar-population systematics beyond the mass-to-light prior, baryonic decomposition errors, inter-galaxy correlations | open |

For fixed catalogue observations `y`, correcting the data to `s(i) y` also
changes their density measure by `s(i)^n`. The Gaussian error normalization
contributes its inverse, so the two factors cancel. The residual quadratic
form is unchanged; adding `2 n ln s(i)` alone would favor inclinations toward
90 degrees even between exact projected fits. At fixed rho, only terms
independent of a0 and all profiled nuisances are dropped. The rho-dependent
determinant is constant within each profile, so objective minima across rho
are not normalized likelihood comparisons.

## Nuisance parameters (profiled on declared grids)

| Nuisance | Prior | Grid | Status |
| --- | --- | --- | --- |
| Disk mass-to-light Upsilon_d | log-normal, center 0.5, width 0.1 dex | 9 points over +-2.5 prior sigma | declared |
| Distance factor d | Gaussian at 1, sigma = e_Dist/Dist per galaxy | 7 points over +-2.5 sigma, clipped below at 0.05 | catalogue-supplied errors |
| Inclination i | Gaussian at i_cat, sigma = e_i per galaxy | 7 points over +-2.5 sigma, clipped to [10, 89.9] deg | catalogue-supplied errors |
| Bulge mass-to-light | fixed at 0.7 | none | declared fixed fallback; the snapshot carries no per-galaxy bulge datum |
| Absent error datum | nuisance fixed at the catalogue value, counted in the receipt | none | declared fallback; count is 0 on this snapshot for both distance and inclination |

## Fitting, reference contours, and residual diagnostics

| Choice | Value | Status |
| --- | --- | --- |
| a0 grid | log10 a0 in [-11.0, -9.5], 301 points, step 0.005 dex | declared |
| Profiling | per galaxy and per a0, minimize the data term plus nuisance penalties over the grid; curves are summed over galaxies | declared penalized objective |
| Objective minimum | grid argmin (inside its own contours by construction); the three-point parabola vertex is a labeled numerical refinement | declared; not called maximum likelihood |
| Reference contours | delta-objective thresholds 1.0 and 3.84, with linear crossings on the grid; every disconnected sublevel-set component is reported | uncalibrated sensitivity contours, not 68.3/95 percent confidence intervals; Wilks coverage is not established because the mass-to-light term is an astrophysical prior and the nuisance optimization is gridded |
| Residual ratios | data quadratic form at the objective minimum, divided by two nominal denominators (nuisances counted fixed or free) | diagnostic only; penalties and boundaries mean these are neither calibrated effective degrees of freedom nor proved bounds |
| Misfit statement | objective/residual diagnostic: high quadratic-form ratios, boundary-pinned contours, nuisance grid-edge stacking; no confidence or posterior quantity | declared |
| Seed | 20260825, fresh generator per bootstrap block | declared |
| Bootstrap | 1000 replicates, common-set galaxies resampled with replacement; channel A re-minimized per replicate; channel-B nuisances held at full-sample point estimates | partial paired bootstrap with an explicit asymmetry, not a full nuisance re-fit in both channels |
| Channel-B estimator | a0_B = (v_A^2)^2 / (G M_b d^2), v_A^2 = (v_obs(r_out) s(i))^2 - d v_bar_cat^2(r_out, U), at the profiled (U, d, i) of the subset objective minimum for the same rho | declared; galaxies with any nonzero retained V_bulge are excluded because table 1 gives only total L_[3.6], not the disk/bulge luminosity split needed for a consistent denominator |
| Verdict rule | direction-neutral tension/consistent labels on the 95 percent paired interval; consistency is shared with the standard null and is not evidence for OPH; a tension counts only against this declared submodel | declared |

## What the receipt shows (headline rows, committed snapshot)

The data quadratic form divided by the two nominal denominators sits well
above one on every row (3.6 to 16.4 when nuisances are counted fixed; 5.7 to
19.6 when counted free), so the declared error family understates the observed
scatter. The delta-objective contours are conditional sensitivity diagnostics,
not confidence intervals; many delta=1 contours also carry the grid-resolution
flag. At f = 0.1 the a0 objective minimum moves from 8.04e-11
(rho = 0) to 5.82e-11 m/s^2 (rho = 0.6): the correlation choice, which is
open, shifts the fit by 0.140 dex and is a large unresolved sensitivity within
this scanned covariance family. Other unquantified systematics prevent a total
systematic ranking. The paired channel comparison is
CONSISTENT_INTERVAL_CONTAINS_ZERO at every (f, rho) combination, for
example [-0.056, +0.146] dex at f = 0.1, rho = 0. Consistency selects
nothing: every model reproducing both relations, including the standard
null, shares it.

Every reference sublevel set in the corrected snapshot receipt is connected.
The receipt format still reports all components, and a synthetic disconnected
curve tests that remote re-entries cannot be discarded. Grid-limited contours
still require denser or continuous nuisance optimization before inferential
use.

## What this objective does NOT do

1. It does not derive a source value of a0. The OPH source does not fix
   a0; a0 enters as a fitted comparison parameter, and the source-value
   question is open. Order item 4's "derive or falsify a source value"
   therefore resolves as: no source value exists to test, and this receipt
   supplies a measurement-side sensitivity contour only. It is not an
   acceptance/rejection band for a future source derivation. Such a prediction
   must be scored against a prospectively frozen, calibrated covariance and
   intrinsic-scatter likelihood.
2. It does not calibrate the intra-galaxy covariance; the equal-correlation
   family is a declared stand-in and the rho scan bounds the sensitivity.
3. It does not model intrinsic scatter; the reduced chi-square rows above
   one say the declared family understates the observed scatter.
4. It does not treat relativistic lensing, clusters, the CMB, structure
   growth, or any cosmological observable.
5. It does not resolve the bulge mass-to-light convention beyond the
   declared fixed 0.7, and it does not propagate luminosity or HI-mass
   measurement errors.
6. It does not arm, freeze, or discharge any prediction, and it is not a
   preregistered contract: every number is a labeled postdiction on the
   seen committed snapshot.
7. It does not authenticate the snapshot; the sha256 pins bytes, never
   provenance or custody.
8. It does not calibrate confidence coverage. The synthetic fixture is a
   numerical regression check under matched toy assumptions, not a calibration
   for the misspecified seen-data objective.
