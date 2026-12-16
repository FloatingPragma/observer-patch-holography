# How finely would the echo clock need to resolve the span?

**2b · Observer comparison.** On the [wide pulse](wide_push.md) compare holder 4174's elapsed times to the heralded returns from 2646 and 175, on matched live and blank copies. These are slots 0, 64 and 199. The [tag protocol](priority_echo.md) gives first home counts \(1+5L\) across \(L\) links, counting the launch write as one. Elapsed **integer** counts agree. Here we use elapsed counts between contacts, without subtracting the remote turnaround. A finer clock, if independently calibrated, would test whether continuous durations inside these bins also agree sufficiently for the [moving ruler test](moving_ruler.md).

[Exact calculation](phase_budget.py) · [Receipt](phase_budget.json) · [Controls](test_phase_budget.py). Inputs are the six printed stop-44 distributions in [wide_push.json](wide_push.json), release 20261203-electric-seams-v1, Level 4 seed 2026120113, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6.

## Two intervals in isolation

Assume prompt additive round trips, stationary within each arm, with calibrated waits, aligned launch edge and ceiling bins. Let \(319<x\le320\) and \(994<y\le995\) be the two elapsed durations. Resolve each unit bin into \(n,m\) equal parts respectively. If live and blank land in the same sub-bin for each duration, the supremum difference in \(x/y\) is

\[
  320/Y-(320-1/n)/(Y+1/m).
\]

Here \(Y=995-1/m\) for two top bins and \(Y=994\) for the worst matching bins. The difference across opposite corners grows with the numerator bin and falls with the denominator bin. Either arm may approach either corner by splitting its positive durations over the prefix and remainder. This uses no adjacent-bin constraints.

To certify a difference at most .000005, **266** equal subdivisions each are necessary and sufficient. Allowing different resolutions, the smallest sum \(n+m\) is 494 for top bins (315,179) or 495 for worst bins (316,179). For separate binary refinements nine and seven bisections suffice and no fixed split of fifteen does. The tests check the next lower budgets over every split. These minima apply to independently resolved intervals and matched reports. Nonadaptive grids need \(n-1,m-1\) extra thresholds per arm. If only upper-edge acceptance matters, one precisely placed threshold per interval tests membership in those top bins.

## With every adjacent upper bound

There is a shorter test if each neighbouring pair independently bounds its corrected duration by five **in the same units**. Write these lengths as \(5-d_j\), \(d_j\ge0\). A single full-span result \(y>995-1/n\) in each arm gives \(\delta=\sum d_j<1/n\). With unit total length, slot \(i\) now has position

\[
 r_i=\frac{5i-\sum_{j<i}d_j}{995-\delta}.
\]

Its shift from \(i/199\) lies between \(-(1-i/199)/(995n-1)\) and \((i/199)/(995n-1)\). Thus every normalized mismatch is below \(1/(995n-1)\). This supremum is sharp at every interior site by shortening only the first live and last blank links. Even all pairwise ceiling bins survive. **202** subdivisions on the full span alone suffice for .000005, and 201 can fail.

For the final signs one can require much less. Let \(D\) be the true live minus blank mean in uniform unit coordinates. Placing the whole deficit on the first link minimizes the live mean, placing it on the last maximizes the blank mean. Using that a probability tail lies in \([0,1]\), the corrected difference is at least

\[
 (995nD-1)/(995n-1).
\]

Allow .000001 absolute error on every reported tail per arm, hence subtract .000002 from the printed \(D\). For \(n=32\) all six lower bounds exceed .00000065. For \(n=8\) the minus preparation at 22 cells still exceeds .0000041. For \(n=7\), shortening those opposite end links by .14 in each arm passes the top-bin test and makes **all six negative**, even with that tail allowance. This last control concerns final signs alone. Different rulers may already change the earlier zero contrasts.

All bounds require the stated bin guarantees after clock and latency errors. The adjacent comparison also requires independently matched rates across holders. The v4 tag readout supplies no controlled fractional offset, and a phase fit to its amplitude would need independent validation. The earliest joint returns are rare even conditional on successful launch, with probabilities \(2^{-129}\) and \(2^{-398}\) on the two spans. These precision targets supply neither such observations nor an identification of echo time with proper distance or gravitational acceleration.
