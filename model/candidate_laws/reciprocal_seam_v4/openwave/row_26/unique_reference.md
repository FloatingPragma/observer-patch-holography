# Can the same entropy meter have a second stationary reference?

**Only a change in the allowed variations or in the meter could give a different full-support stationary table.** This restriction matters if a [second flat comparison](flat_strength.md#one-more-flat-comparison-removes-the-unknown-zero) is required to saturate the entropy bound in its own region. A second source measured away from equilibrium need not pass this test.

[Test with one reference](area_ratio.md) · [Calculation](unique_reference.py) · [Pinned readings](unique_reference.json) · [Checks](test_unique_reference.py)

## The whole comparison

Use the same simulated Level 1 contacts on 0–16–12, with launch and manifest as in the [first experiment](patch_charge.md#what-is-measured). The measured table w resolves 26 outcomes with odd weights q equal to 0, a and b in multiplicities 10, 8 and 8. Here a=(1−1/√7)/2, b=1−a. Observers infer p=q·w from timed repeats or from the pooled first-arrival contrast C=(1+3p)/8. To identify the table itself requires resolving the channels or the corresponding branch symmetry and [end comparison](finite_surplus.md#two-readings).

Hold the area rule and its gain fixed. Write F(w)=H(w)+P(p), with H the entropy of the measured table and P either 2K/C or −2λ log C as in [the two calibrations](product_zero.md). A constant added to either rule drops out. At the supplied experimental reference, w★ is proportional to exp(−2s q) and P′(p★)=−2s. Thus the first variation vanishes on every normalized tangent.

For any full-support table and direction d of sum zero, write B=Σ dᵢ²/wᵢ. Cauchy's inequality gives (q·d)² ≤ Var(q) B ≤ bp B. Hence

    F″[d,d] = −B + P″(q·d)² ≤ −(1−m)B.

The reciprocal has P″=288K/(1+3p)³ and m=288Kb·4/81 < .628. The product rule has P″=18λ/(1+3p)² and m=18λb/12 < .317. The two maxima follow from

    4(1+3p)³−81p = (6p−1)²(3p+4),
    (1+3p)²−12p = (1−3p)².

This proves strict concavity. In fact a **single** admitted direction d=w★−w at a different reference w suffices. Integrate along the mathematical segment to the stationary table. The initial derivative toward w★ is at least (1−m)‖d‖₁² ≥ 4(1−m)(p★−p)²/b², since B≥‖d‖₁² and the range of q is b. No physical interpolation of the two regions is used. The crucial premise is that the indicated derivative is permitted **at fixed proper volume in the second region** with this same entropy and area response. An externally changed volume alone supplies no such derivative.

## A neighbouring pair needs less

On mixtures uniform within each sign, the pair has six even outcomes and three odd. Its entropy derivative per unit p is log((1−p)/(2p)). Add P′/2. The positive area curvature divided by the magnitude of entropy curvature is p(1−p)P″/2 ≤ m/(2b), below .456 or .230 respectively. Thus the sole zero of the derivative is p★. Any admitted fixed-volume variation within this family with nonzero dp decides the pair test. Time stationarity under the registered sweep alone is insufficient.

## Try 1.10 times the flat radius

Take the zero-offset proposals at exactly this radius ratio. Allow ±.0003 in **each** pooled contrast, with the prescribed gains and reference weights fixed. Insert C★+.0003 into C★/1.21 or C★^1.21, then add .0003 before converting to an upper p. Both endpoints lie below p★. The minima below apply per unit interpolation toward w★ or per unit p respectively.

| Area rule | Target contrast | Whole slope above | Pair derivative above |
|---|---:|---:|---:|
| Reciprocal | .172689 | .0284 nats | .419 nats |
| Product | .150404 | .1376 nats | 1.143 nats |

**Control.** A direction changing p need not decide the whole test. As a mathematical restriction hold the symmetric total S fixed. On weights (S,L,H) uniform within ranks choose H/L=exp((b−a)P′(p)) and aL+bH=p. Both targets admit positive weights. For all normalized changes fixing S the whole derivative now vanishes, including transfers from L to H that change p. The checks replay the actual visits, recover S from the end frequencies and verify the gradients on all 26 entries. This restriction is a control, with no identification of S as physical volume. An independently established volume tangent, a boundary calibration across volumes and the interpretation of the readings as proper area remain separate requirements.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
python -B -m "$p.unique_reference"
python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_unique_reference"
~~~
