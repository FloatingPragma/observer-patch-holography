# Which decays are measured, and what fixes them?

**2a · Finite implication for the [two readings](README.md).** The transfer below acts on instantaneous reports at the specified cuts. It assumes independent, equally weighted choices of the two donors at each step and an initially uniform report. Reflection leaves each answer label fixed. These are precise restrictions. They permit checking reflection on **every** function of the joint report, including products.

## From the conditional counts to both reflection tests

The four increments in (A,B) modulo three are (0,0), (1,1), (1,−1), (1,0). The repeated use of e gives minus its increment. Thus one command gives the difference of two independently chosen increments. The extra grants in the 14-receipt protocol add zero modulo three. The [measured one-step tables](modes.py) check every transition at every start, first on 54 settings and then on nine.

Let I be identity, P average over B at fixed A, and J average over all nine answers. These are nested orthogonal projections for the uniform inner product. Counting the 16 differences gives

    T = (I + 6P + 9J)/16
      = J + (7/16)(P−J) + (1/16)(I−P).

The transition depends only on the current report. T preserves the uniform weights and is symmetric, so the stationary process is time reversible. For any statistic on one side of a reflection through a reading, condition on that reading. The two sides then give the squared norm of the conditional mean. For a reflection between readings, the same argument gives the quadratic form of T on those means. Both are nonnegative for every complex statistic, with conjugation on reflection. These claims are for the enrolled Markov experiment. The order of the exhaustive tour itself need not be stationary.

**A comparison without knowing the precise donor bias.** If N has probability p and the three leaves have equal shares of the remainder, the second factor is p². The first factor is the squared modulus of p+(1−p)exp(2πi/3), or 1−3p+3p². Hence one measured factor r for B predicts 1−3√r+3r for A on this family. The [checker](modes.py) reweights the complete table with N given weight n=0 through 6 and each leaf weight one. Every comparison obeys the formula. A control with donor weights (0,1,1,2) in N,W,P,Z order retains 1/16 for B but changes A to **1**. The balance assumption matters. These are reweightings of observed conditional answers, with no claim that the lab selects these probabilities.

## A diffusion and an oscillation

Independently reset the whole answer to uniform at rate log(16/7) and reset B alone to uniform at rate log 7, in units of one command. The generator is

    L = log(16/7)(J−I) + log 7 (P−I).

Its exponential at one step is exactly T. This classical jump process reproduces every experiment that uses only these sampled reports. An isolated, stationary sinusoidal mode would instead give C(2)=2C(1)²−1 at unit variance. The [two-step census](same_clock/held.py) gives positive C(1)² on both measured contrasts. Neither is zero or one. The oscillatory prediction is negative for both. This excludes the single-frequency real-time proposal for these readings. A broader spectrum or a description with continuing inputs remains possible.

Logarithms of the two transfer factors give decay parameters log(16/7) and log 16. Identifying them as gaps of a physical Hamiltonian would require a justification of that reconstruction, an independent clock conversion and another energy or frequency comparison. The controller itself provides a competing explanation.

## Why the full 54-label record fails

For the three-block drive **without** the seven additional grants, one can ask whether the positive report could include more of N’s calibrated 54 settings. Use the same [finite moment argument](SINGLE.md#which-reports-pass-at-every-lag) with characters indexed by r modulo 18 and s modulo 3. If the single-block eigenvalue at (r,s) is λ, the three-block eigenvalue is λ times the single-block eigenvalue at (2r,2s). The last two blocks use the same donor.

The [integer check](modes.py) finds the following exhaustive list of real values.

| r | s | 16 times the eigenvalue |
|---|---|---:|
| 0 | 0 | 16 |
| 6,12 | 0 | 7 |
| 0,6,12 | 1,2 | 1 |
| Each r above plus 9 modulo 18 | same s | negative of the listed value |

Every other eigenvalue is nonreal. Thus the largest instantaneous report satisfying the stated positivity tests is exactly (A,B). Each answer indicator of any qualifying report must use only its nine characters. Conversely any deterministic function of the positive joint process inherits reflection positivity. H is excluded already by its parity.

**What if one samples less often?** For r not divisible by three, none of the eigenvalues v can have a real positive-integer power. Otherwise v divided by its conjugate would be a root of unity in the field of 18th roots. Every such root is an 18th root. Indeed adjoining one of order n generates the field of roots of order lcm(18,n), whose degree must still be six. Euler’s totient formula then forces n to divide 18. The checker excludes v equal to the conjugate times any of the 18 roots, including the possibility v=0. The moment test therefore allows at most (a modulo 6,b) even after any fixed integer grouping. At a=0,6,12 with b=0 the values of H span 0,2,4. That enlarged report still cannot give H. With the controlled return to H=1 this obstruction is avoided by physical grants.
