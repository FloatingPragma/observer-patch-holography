# Can a shape comparison replace a second clock?

**Near a uniform reference, yes, if observers can compare the transverse size of a tube with its local longitudinal size.** Five dimensionless ratios suffice for six sites under the [tube equations](../row_26/pair_area.md) with no alternating spring factor. At fixed volume and mass coefficient the ratios determine even the common change of area. Farther from uniformity two solutions with identical optical ratios L/N and A/N² differ in end area by a factor of 10.12.

**The six holders can already make a related comparison of colour directions.** It predicts a held signed transfer of −1/8 on all five links while retaining a separate source signal. Its mixed part would measure adjacent areas under one extra physical hypothesis. The control below shows why the colour data alone cannot establish that hypothesis.

[Release calculation](pair_shape.py) · [Recorded rates and separate synthetic control](pair_shape.json) · [Tests](test_pair_shape.py) · [Clock alternative](weak_area.md) · [Wave coefficients](../row_26/pair_ruler.md)

## 2a · Two local preparations and one visit

Use the [same six holders and five preparations](weak_clock.md) at Level 4, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. In order they are 288–291–290–481–483–480. Count continuing records including waits. Stop fresh copies on the first visit of the chosen link. For links 01,23,45 allow the free A visit before testing B. The unperturbed preparations are stationary under either visit. Keep the other matched contacts live. All numbers are calculated follow-ups.

Immediately before that visit each of the two holders independently replaces its colour with probability η=1/2. Pool the decisions. A replacement supplies

    χ(x,α) = √(1−x)|1⟩ + exp(iα)√x |2⟩.

Set the left phase to zero. Set the right phase to 0 or π. Each holder has settings 0,1,2 with nominal colour-2 probabilities 0,1/4,1/2. After the visit choose one common basis uniformly among the [four](../row_26/one_visit.md) and record the probability m of equal colours. Keep every attempt. The shared axes, preparations, replacements and matching of the terminal records are supplied.

The [odd probability](../row_26/pair_extension.md) is 1−2m. Twice this probability measures I−Swap, unchanged through the visit. For a product it is one minus the squared overlap of the two colours. In particular it is sensitive to both the amount and relative phase of the tilts.

**The original source is still visible.** Neither holder is replaced on a quarter of the trials. Each single-holder marginal is uniform. At setting 00 the reference gives m=3/8. On 290–481 the inner and even inner trials give 3/8 ∓ 1/6144, since the original odd rate changes by ±1/768. Each pair of opposite settings tests the source on the same preparation as the tilt comparison.

### Infer the scale without assuming the two tilt sizes

Write D=2(1−2m)/η². For each sign of the right tilt form

    Jᵢⱼ = Dᵢⱼ − Dᵢ₀ − D₀ⱼ + D₀₀,
    T = −(J₀phase+Jπphase)/4,      B = (Jπphase−J₀phase)/4.

Here i,j index settings. The subtraction removes all one-holder terms, even if the individual settings are nonlinear. Test an overlap contribution of strength C with actual tilts xᵢ,yⱼ, fixed angular axes and calibrated zero,

    C [x+y−2xy−2√(xy(1−x)(1−y)) cos α].

Then T=Cxy and B=C√(xy(1−x)(1−y)). A quadratic response with only a phase-dependent cross term would give T=0. Withhold setting 22. At settings 11,21,12 the measured (T,B) are (1/16,3/16), (1/8,√3/8), (1/8,√3/8). Compute

    h=T₂₁/T₁₁=x₂/x₁,      k=(B₂₁/B₁₁)²/h=(1−x₂)/(1−x₁),
    x₁=(1−k)/(h−k),        x₂=h x₁.

Exchange 21 and 12 to find y. Thus C=T₁₁/(x₁y₁). The inverse needs nonzero contrasts and distinct tilts. Every link on every arm returns **C=1**, recovering the nominal settings. The [controls](test_pair_shape.py) also recover .93 and 1.07 on synthetic inputs with unequal unknown tilts and additional single-site terms.

**Held transfer.** At 22 the prediction is T=B=1/4. The two match probabilities are m₀₀ and m₀₀−1/16. On separate copies use right phases +π/2 and −π/2. The left holder records colour 2. The registered (I+i Swap)/(1+i) turn adds i times half the commutator of right and left input densities to their mean on a product input. Thus the positive-phase hit probability minus the negative-phase one is −2η² B/C=−1/8. A single replacement has a uniform partner and contributes no phase difference. On all 25 tests the two probabilities are 17/48 and 23/48. Conjugating the turn as a changed-law control preserves the calibration table but reverses this last difference.

With absolute error 10⁻⁸ per match probability, including rounding, each T,B has error at most 32 times that amount. Substituting the extreme ratios in h,k gives |C−1| below .0001 at the nominal values. The receipt divides integer rates by 10¹². This is a resolution calculation with known replacement fraction. It gives no achieved sampling precision.

## 2b · Which physical interpretation would make C an area?

In the [tube](../row_26/pair_area.md), let rᵢ be the positive field gains and g=1/√2. The geometric link stiffness is g rᵢrⱼ = √g √(Aᵢ Aⱼ) on adjacent sites, including the alternating ambiguity in A. Suppose the spatial term extends the small-field spring to the squared colour separation above, multiplied by a **common squared field scale** f² and this stiffness. The small-tilt tangent must be the same geometric field, expressed as f times a dimensionless tilt. Also require one common conversion of this spatial term into the measured contact score. Up to this conversion C would then equal f²√g √(Aᵢ Aⱼ). Constant f and conversion across comparisons would imply no change in the five adjacent area products.

**Why the calibration remains open.** Only the double replacement survives in J. The pair is then independent of its old colours. The unchanged coefficient follows for every input of the registered swap. The test can detect a change of the overlap response, but it cannot tell whether a metric change alters the physical field calibration. At quadratic order even the mixed term of the geometric spring cancels the gains when expressed in the measured fields zᵢ=rᵢφᵢ. For example, allowing a local field scale fᵢ proportional to 1/rᵢ makes g rᵢrⱼ fᵢfⱼ constant on every link. The measured tilts zᵢ/(rᵢfᵢ) then also stay fixed. This reproduces the mixed response with changing areas. The [proper work control](../row_26/work_metric.md) already rules out the simplest scalar work assignment for the path stress.

## A sufficient comparison of physical shapes

Suppose each holder could compare a transverse scale √Aᵢ with a longitudinal scale Lᵢ on the same static patch, with common conventions. Write Oᵢ=Aᵢ/Lᵢ². A simultaneous comparison of transverse and longitudinal round trips with the same calibrated local propagation speed and known service delays would suffice. This requires independent paths. The [existing phase comparisons](../row_26/phase_volume.md) calibrate longitudinal dispersion in cells and sweeps. The colour angle above supplies no transverse path. All controls in the rest of this section are geometric.

Take the tube without the alternating spring factor, so Aᵢ=√g rᵢ² and Lᵢ=Nᵢ/√g. Put v=2(1−g), a=g/(2v), and let P subtract the six-site mean. With x=P ln A, the tube equation gives

    uᵢ = μ² Nᵢ²/v = 1 + 2a Σⱼ [1−exp((xⱼ−xᵢ)/2)],
    P ln O = P(x−ln u).

Sum over neighbours only. At flat reference the derivative on centred vectors is I−aL for the ordinary path Laplacian L. Its eigenvalues are 1−a[2−2cos(jπ/6)] for j=1,…,5. None vanishes. The smallest absolute value is 2a−1. Consequently small changes of **five ratios** Oᵢ/O₀ determine the five relative area changes. For fixed V,μ the remaining common area ratio follows from

    V μ = √(v/g) Σᵢ Aᵢ √uᵢ.

There is no need to know the numerical value of Vμ to compare the two normalizations.

**Finite stability.** Require |xⱼ−xᵢ| ≤ .02 on each edge in both solutions. The straight segment obeys the same bound. Put e=exp(.01)−1 and d=4ae. Then |uᵢ−1|≤d. In the derivative of ln u each neighbour difference now has coefficient a exp((xⱼ−xᵢ)/2)/uᵢ. Its departure from a is at most a(e+d)/(1−d). Thus each absolute row and column sum of the matrix error is at most 4a(e+d)/(1−d)<.085. The Euclidean operator norm obeys the same bound, and centring cannot increase it. Integrate the error against the fixed displacement between the two solutions to get

    ‖Δx‖₂ ≤ 8.183 ‖P Δ ln O‖₂.

This proves uniqueness for compatible data in the stated interval. It does not claim that arbitrary measured data admit a tube.

### Why a restriction on shape is essential

Take μ²=v. Try N=(a,b,c,c,b,a) and r=K N. Here a,b,c denote lapse values. The equation becomes (vI+gL)N=vN³ componentwise. With h=v/g the first two equations and the third residual are

    b=(1+h)a−ha³,    c=(2+h)b−a−hb³,    R=(1+h)c−b−hc³.

The [exact test](test_pair_shape.py) brackets opposite signs of R at .39285 and .39286. Throughout that small interval b and c are positive by direct substitution. The solution is approximately (.392851,.668072,1.249727). Reverse this triple and mirror again. Both arrangements have volume six for the same K²=3/(a³+b³+c³). On both, Lᵢ/Nᵢ and Aᵢ/Nᵢ² are identical at every site. Even all such optical data, the measured wave operator, equal end areas and the volume therefore allow end areas differing by a factor **(c/a)²≈10.11986**. A calibrated end-to-centre proper rate comparison would distinguish the arrangements. The example concerns the supplied tube, without an identification of its cross sections with any of the three spherical entropy regions.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -W error -m "$m.pair_shape"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_pair_shape"
~~~
