# A third boundary comparison for observer 481

**Two elapsed records select four real holders. Changing the starting layer selects the reflected four and gives the same information reading.** If the three readings measure concentric spherical areas, the middle clock then has a lower bound independent of any common area gain or offset.

[Replay](third_cut.py) · [Readings](third_cut.json) · [Checks](test_third_cut.py) · [Boundary code](phase_capacity.md)

## 2a · Which records reach 481?

Use the [Level 4 bridges](shared_relays.md) 291–290–481–483–480 of release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Simulate the [reference A and matched rival B](contrast_mass.md) on the same live path. Compare three initial registers.

* Take 481 and its two direct neighbours as the inner three.
* Starting immediately before the first layer, the possible launch inputs to 481's second record are 291–290–481–483. Holder 480 cannot yet affect it. Starting instead just after one undisturbed layer selects 290–481–483–480.
* Either way 481's third record can depend on all five.

On separate copies send a [signed π/6 pulse](../row_27/port_pulse.md) from one end and read the aligned hit at 481. The difference of the two signs is zero at record one. At two it is −.047678718 on the selected end and zero on the other. At three the differences are −.011657465 and −.047678718. The starting layer reverses the two ends. Errors of .001 per hit still separate arrival from zero. This checks the dependency ordering without turning elapsed records into durations.

On fresh copies evaluate the [pulse code](phase_capacity.md) **on each initial register**, by combining colour records at that cut. Use the selected end as sender for four and five and its adjacent inner neighbour for three. The individual signal at 481 is a timing check. It does not yield these joint Holevo informations. Discarding the fifth output after it has interacted with the others would be another experiment.

| Preparation | χ₃ | χ₄ | χ₅ | ρ = (χ₄−χ₃)/(χ₅−χ₃) |
|---|---:|---:|---:|---:|
| A | .053810125 | .100686601 | .164310801 | .424218905 |
| B | .053810125 | .100686601 | .161097850 | .436923009 |

Both origins agree at this precision. With C the centre triple and L,R the ends, χ₅−χ₄ equals H(LC)+H(CR)−H(C)−H(LCR), the conditional mutual information of the ends given C. Only the last term changes on the ideal matched family. A random choice of origin with the choice retained gives the same mean reading.

## 2b · A clock test without an area zero

Assume separate surveys justify concentric areas proportional to χ plus a common offset, with positive slope. This is a hypothesis about effective regions around 481. The four-holder register is asymmetric. The dependencies alone supply neither a spherical shell nor a station on it. In particular the inner neighbour set and the four-holder set need no distinct elapsed times. Test the following only with calibrated proper clocks at the corresponding radii.

Use the outer radius as unit, with inner and middle radii x,y. Affinity gives y²=(1−ρ)x²+ρ. Assume the [static spherical vacuum equations](../row_27/contrast_exterior.md) throughout this annulus in one preparation. Write f(t)=1−h/t−λt², h and λ nonnegative, and f≥.81. Let Z₃,Z₄ be squared clock rates relative to the outer clock, f(x)/f(1) and f(y)/f(1). Then

    D = Z₄ − (1−ρ)Z₃ − ρ
      = h/f(1) [(1−ρ)/x + ρ − 1/y]
      ≥ 1.04 max(1−Z₃,0)².

The vacuum term cancels from the numerator. Strict concavity of −1/√u in u gives D>0 for h>0. For the quantitative inequality divide the bracket by (1/x−1)². The result is

    ρ(1−ρ) x(1+x)(1+x+y) / [y(x+y)(1+y)] ≥ ρ(1−ρ) x.

Here y≤1. Use 1−Z₃≤h(1/x−1)/f(1), h≤.19x and f(1)≥.81. The coefficient is at least ρ(1−ρ)·81/19 >1.04 for .423≤ρ≤.438. This interval allows .000042 absolute error per information reading. Use the extremal allowed ρ and clock ratios in a test.

**Geometric control only.** Set the area intercept to zero. Use the common inner and middle readings from B for both, to rounding precision. Take A flat and λ=0. Matching the three-to-five shell volumes determines h for B as .05691. Then Z₃=.95593 and Z₄=.98401. Straight interpolation would give .97519, failing the bound by more than .002. The three-to-four shell gains .004418 in volume divided by 4π times the cube of B's outer radius, over 44% of the volume of A's extra exterior shell in these units.

**Do not also match the inner shell volume.** With χ₃ and χ₄ unchanged, its two area radii are unchanged. For common vacuum term and a larger mass, the proper volume between those same radii strictly increases because 1/√f increases throughout. Equal volumes for that subannulus would forbid the mass change. No such volume or clock survey is inferred from the code.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.third_cut"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_third_cut"
~~~
