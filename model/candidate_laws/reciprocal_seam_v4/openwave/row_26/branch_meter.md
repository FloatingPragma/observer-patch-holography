# Can one observer recover the shared energy reading?

**Any of the seven observers can recover the same frequency distribution on matched trials, including on coherent inputs.** There is a sharp distinction between retaining amplitudes in a local instrument and writing down each arrival. Recording the individual arrival times destroys the calibration. The measured energy here is a relative sweep phase. A local detector can access a quantity belonging to the entire guide.

[Reports](branch_meter.json) · [Experiment](branch_meter.py) · [Checks](test_branch_meter.py) · [Lean identities](BranchMeter.lean) · [Shortest steady test](short_meter.md) · [Regional challenge](mode_regions.md)

## 2a · What two observers could miss

Use the [seven holders](seven_flow.md) from release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Simulate follow-ups with one colour 2 among six 1s, all charges equal, exterior fixed at G. Prepare equivalent copies at write five. Keep the [exchange order and action](edge_action.md), four continuing writes per sweep including waits. A clock reading is a count on the named holder's own record from the matched release. The archive supplies the contacts. The longer trials, coherent apparatus and calibrations below are supplied for this test.

Let F be the one-mark sweep. Use coordinates I, ReHerm F, ImHerm F, …, ReHerm F³, ImHerm F³, where ReHerm U=(U+U†)/2 and ImHerm U=(U−U†)/(2i). In this basis set

    Z = (−60, 3, −97, 64, 0, −8, 24).
    ρ(t) = ρ★ + t Z/7,       t = 0, ±1/32.

Use the [full-rank Gibbs mixture](regional_action.md#the-gibbs-comparison) with weights proportional to exp(−ωₖ) in the measured frequency basis. The two endpoints are positive. The preparation commutes with F. The following facts hold independently of the reference whenever the variations are allowed.

* Give one party A,B,F together, another D,E,G together and C its own report. On every single terminal cut the reduced comparison of each party is unchanged. All three diagonal blocks of Z vanish separately, including their trace. The all-1 outcome when the mark is outside also stays fixed. The [18 causal cuts](rim_clock.md) exhaust the local visit orders between C contacts. The same statement holds after any number of sweeps. Terminal data on **separate copies** stay blind even if the parties choose different stops. Correlations between parties on a common copy are outside that exclusion.
* The missing direction is unique for steady preparations. At five read normalization, mark rates at A and B and odd rates on AB, AF and BF. Terminal comparisons can use [shared random bases](one_visit.md) even on AF. Append one more odd rate, BC. The seven rows have exact determinant 1/262144 on the basis above. Z gives zero on the first six and 1/2 on BC. Thus the two endpoint BC rates differ by 1/224. A single cross-branch comparison resolves the ambiguity.
* A time comparison also works. At five apply phase i to colour 2 at B. Read the mark at B at nine. Its slope is −1/56 per unit t. At A the corresponding slope is zero after one sweep and −3/112 after two. With no phase applied each slope is zero. These are disturbed trials. Terminal contact prices and terminal counts can be compared on untouched copies.

The relative mean frequency changes by **.2162441574 radians per sweep per unit t**. Under the [common ramp](edge_work.md), the shares on CD and BC each increase by .10773452 and the four others each increase by .00019378. The interval check uses 32,768 bins and bounds the smaller slopes strictly above .00089/7. Thus **no** isolated one-stop regional entropy on ABF, DEG or their subsets can have the required derivative for a fixed nonzero nonnegative weighting of these shares. This exclusion includes the outer two-holder regions. It requires that specific source split and fixed weighting.

## 2a · Read the complete spectrum at one holder

On each new trial one holder a uses N fresh local colour-1 memory slots. At local writes 5,9,…,5+4(N−1), swap the local colour into the next blank. Store the alternatives coherently with stable relative phase. Defer the final measurement. The guide continues with the blank at a after each swap. All slots carry the same charge, so the common electric phase cancels. The model supplies the guide evolution. The extra swaps, memory isolation and final local measurement are experimental operations whose autonomous implementation remains open.

Write P=|a⟩⟨a|. On the still circulating branch use R=F(I−P). Stack the rows Yⱼ=⟨a|Rʲ for j=0,…,N−1. The mark can enter the memory only once. Afterwards the all-1 guide is unchanged. Hence

    Y†Y = I − (Rᴺ)†Rᴺ.

The last free sweep included in Rᴺ changes no norm. A local filter M=√η (Y†Y)⁻¹Y† has MY=√η I. It is a permitted contraction precisely when η≤λmin(Y†Y). Indeed that eigenvalue is the square of the smallest singular value of Y. Any filter returning the complete input with uniform gain must obey the same inequality by testing that singular direction. Exact integer signs of principal minors at successive counts certify the first crossing. Adding another slot can only increase Y†Y.

| Single holder | First N for η=1/2 | Last local write | λmin one slot earlier | λmin at N |
|---|---:|---:|---:|---:|
| B or D | 27 | 109 | .49236 | .51585 |
| C | 54 | 217 | .48755 | .50295 |
| A, E, F or G | 82 | 329 | .49806 | .50231 |

Seven slots suffice for strictly positive uniform gain by the nonzero determinants. Fewer than seven rows cannot have rank seven. These minima refer to this full-swap schedule and **complete** recovery. For only a steady mean [a shorter positive measurement](short_meter.md) suffices.

Run all seven independent instruments out to N=82. The filter is chosen using propagation and the slot schedule before specifying a final question. For a frequency report, test the outputs in the independently calibrated mode basis V. Each test has just eight outcomes. Report k with probability η(V†ρV)ₖₖ, or a miss with probability 1−η. Include the mark still on the guide and every rejected outcome in the miss. The [matrix proof](BranchMeter.lean) establishes the response for every final effect once the inverse exists. The [simulation](test_branch_meter.py) replays the swaps in the extended 89-position space and checks the operator identity, including off-diagonal inputs. Different holders use separate preparations. Extracting the only mark at several sites on one copy would change the experiment.

**Control.** Read the memory slot index before applying the filter. This dephases the stored alternatives. Even on quiet, each observer's resulting frequency score Σωₖ Pr(k) exceeds .18 where the coherent instrument gives zero.

## 2b · An entropy derivative with a known source

For a supplied Gibbs reference with inverse scale β, differentiate the entropy of all eight reported outcomes in any normalized direction. The miss is constant, and log Pr(k) is a constant minus βωₖ. Therefore

    δS_report = ηβ δ⟨ω⟩.

The [Lean proof](BranchMeter.lean) uses only these two premises. For β=1 and η=1/2 the measured derivative on Z/7 is **.10812208 nats**. It is evaluated from the report slopes and the reference probabilities. The energy difference between the two endpoints is about .01352. If the absolute probability error per mode and endpoint is ε, the error on one decoded mean is at most 2εΣωₖ=6πε. The endpoint ordering survives ε<.00035 with exact preparation, gains, clocks and phases. Carry systematic errors separately.

## The exact deficit away from equilibrium

On the seven modes write p for any frequency distribution and p★ for the Gibbs reference. The report probabilities are ηp with a constant additional miss. Expanding both entropies and using ln p★ₖ=−βωₖ−ln Z★ gives the finite identity

    H(report p) − H(report p★) = ηβ Δ⟨ω⟩ − η Σₖ pₖ ln(pₖ/p★ₖ).

Use zero for a vanishing numerator. The last sum is nonnegative by convexity of x ln x and vanishes exactly at p=p★. This bound cannot distinguish coherences at fixed weights. At the minus and plus endpoints the deficits from the tangent are .00070758 and .00059831 nats, respectively. The [test](test_branch_meter.py) compares the independently computed energy change, observed entropy change and divergence on every holder's eight outcomes.

The bound proves stationarity of H(report)−ηβ⟨ω⟩ at that reference. To use it for fixed-volume gravity one would have to prove independently that the physical boundary term has the required opposite derivative on the same region, with the correct spatial kernel. Naming the negative energy term as area would insert that premise.

This gives a common entropy derivative with a measured **whole-guide** source. The mode frequencies come from an action with a specified unwrap. Its zero is the uniform quiet mode. The result does not supply a vacuum selection principle, an absolute mass, a proper spatial kernel or a variation of area at fixed volume. [Changing the surveyed radius](mode_regions.md) tests precisely this gap.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.branch_meter"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_branch_meter"
~~~
