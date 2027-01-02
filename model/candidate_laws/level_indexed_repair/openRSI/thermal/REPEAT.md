# When does a repeat measurement cost more than every pair correlation?

**2a · [PC-008733](https://openrsi.foundation/openrsi-physics/commons/p/PC-008733/) and OW-03 calibration.** On observer 10's paired releases the record averages admit a **seven-level** thermal model on the admission count. The same model fits every two-point function of every real score assigned to those cyclic positions. On the issue count ten levels suffice. A repeatable yes/no instrument faces a much stronger test, even with errors.

| Chosen step | n | Minimum for all pair correlations | Early repeat threshold certifying at least n levels |
|---|---:|---:|---:|
| One paired admission | 20 | 7 | $1/360$ |
| One issue at 10 | 39 | 10 | $1/1443$ |

The thresholds concern a conditional probability averaged over pairs of dates. They require a hit rate $1/n$, repeatability on immediate remeasurement, a faithful stationary preparation and a common unitary step. Temperature and a projection update need not be known. Below we allow imperfect repeatability too.

[Reader](repeat.py) · [Two full cycles](cycles.json.gz) · [Acquisition](acquire.py) · [Exact clock cost](HEAT.md) · [Joint thermal tables](JOINT.md)

## What is in the record

Use bounded opening 1486, shift, route and command zero, thresholds 113 and 118, both intake priorities. At clearance admit one unit each at 10 and 3 together. Mark only the first issue by 10 after this admission, and only if it pays collector 42. Continue through clearance and repeat.

Observer 10 records one hit in 20 admissions and one hit in 39 issues. The second cycle repeats the first in all eight signed books. Uniformly weighting the starting positions gives the stated hit rate and no second hit at distances 1 through $n-1$. This is an empirical calculation on a driven word. A faithful thermal preparation, equal physical periods, independent random starts and operations on quantum inputs are additional premises.

**What changes with the counter.** In the separate [single-grant experiment](PAYMENTS.md) the two preparations disagree on the correlation of sending first to 3 when the sample number is the admission. On the issue counter that very same indicator, zero on later issues, repeats every three issues on both preparations. Its phase shifts by one. Their admission-indexed autocorrelation lists for sending first to 23 agree, as do the lists for sending first to 42. An independent lab must say which events it times.

## Why all second moments can be cheap

For a uniformly sampled cyclic position let $b_j$ be the indicator of one hit, with j indexing all n translates. These n indicators span every real score on the positions. The [sharp scalar construction](PAYMENTS.md#sharp-scalar-comparisons) at any fixed positive inverse temperature gives one centered Hermitian observable with the normalized correlation of b. Rescale it to the recorded standard deviation and add its mean times the identity. Its translates have exactly the Gram matrix of the n indicators. The sampled evolution permutes the translates cyclically since every active phase is an nth root of unity.

Assign each score the same real linear combination of translated operators as of the indicators. Bilinearity gives every complex two-point function, including cross terms at every integer lag, on **one** Hamiltonian. The scalar lower bound for b still applies. This proves the dimension column. The assignment need not preserve positivity or products. In particular it cannot make b a projector at that dimension. Knowing all these inner products is weaker than validating the actual transformation on a hit.

## A repeat experiment with no prescribed update

Begin each trial in the same full-rank stationary density $\rho$. Write $0\le F\le I$ for the yes effect and $p=\operatorname{Tr}\rho F>0$ for its probability. On a hit let the normalized output be $\sigma$. Include all retained information in the d-dimensional model. Choose the delay independently of this output. Apply k steps of one unitary U commuting with $\rho$, then use the same effect. There are no intervening tests, timing labels or free side memory. Define
$$
 q_k=\operatorname{Tr}F U^k\sigma U^{-k},\qquad
 \delta=1-q_0,\qquad
 L=\frac{2}{n(n-1)}\sum_{k=1}^{n-1}(n-k)q_k .
$$
One way to measure L is to choose two different dates uniformly from a run of n, start on the earlier date and test again on the later one. Keep only initial hits. A separate immediate repeat checks $\delta$.

**Sharp bound for exact repeatability.** If $\delta=0$, $p=1/n$, $n\ge3$ and $2\le d<n$, then
$$
 \boxed{L>\frac{n-d}{n(d-1)}.}
$$
This is the infimum for every such d and n, already for a projective detector with a rank-one hit and at any prescribed positive inverse temperature. One level cannot give this p and repeatability. Testing $d=n-1$ gives the thresholds in the table. For $L=0$ the n-level cyclic model in [the binary construction](PAYMENTS.md#requiring-a-binary-outcome) attains the minimum.

**With errors.** Let $e=\sqrt\delta$ and $b=\min(1/d,p+e)$. For $d\ge2$,
$$
 L+e\ \ge\
 \frac{n\left(b^2+(1-b)^2/(d-1)\right)-1}{n-1}.
$$
Use simultaneous upper bounds for $p,\delta,L$ to test exclusion. The right side decreases up to $b=1/d$. The version with errors is a sufficient test, with no sharpness claim. A one-dimensional instrument always has $q_k=p$. For either counter even $p\le 1/n+10^{-5}$, $\delta\le 10^{-10}$ and L at most half the tabulated threshold exclude every $d<n$. The archive supplies no such error estimates.

## Proof

First $\sigma\preceq F+eI$. For a pure output $\psi$, put $u=1-\langle\psi,F\psi\rangle$. For $t>0$ with $t\ge\sqrt u$, convexity of the reciprocal on $[t,1+t]$ bounds
$$
 \langle\psi,(F+tI)^{-1}\psi\rangle
 \le \frac u t+\frac{1-u}{1+t}\le1 .
$$
Conjugating the rank-one projector by $(F+tI)^{-1/2}$ proves the operator inequality. Take the limit if u vanishes. Mix pure outputs and use concavity of the square root for the general statement.

In a common eigenbasis of U and $\rho$, some diagonal entry of F is at most p. Thus one diagonal entry of $\sigma$ is at most $p+e$. For $e=0$ and $dp<1$ this is strict. Otherwise faithfulness forces every diagonal entry of F to equal p, yet $q_0=1$ requires an eigenvalue one. The squared diagonal norm of $\sigma$ is therefore at least $b^2+(1-b)^2/(d-1)$ by spreading the remaining weight evenly. The lower bound is strict when $e=0$ and $dp<1$.

Set $\sigma_j=U^j\sigma U^{-j}$. All n diagonals coincide. For $j>i$,
$$
 \operatorname{Tr}\sigma_i\sigma_j\le q_{j-i}+e .
$$
The trace of the square of $\sum_j\sigma_j$ is at least its squared diagonal norm and at most $n+n(n-1)(L+e)$ by the overlap bound and $\operatorname{Tr}\sigma^2\le1$. Division gives the claim.

## Why the threshold cannot be raised

Take d distinct nth roots of unity as the step phases, including 1. Give the latter energy zero. Lift all other energies by arbitrarily many whole turns in units $\hbar/\Delta$, preserving their phases. The Gibbs ground probability g tends to one. Let F project on a unit ray with squared amplitudes
$$
 x=\frac{p-(1-g)/(d-1)}{g-(1-g)/(d-1)},\qquad
 y=\frac{1-x}{d-1}
$$
on the ground and each other level respectively. For sufficiently large lifts $0<x<p$ and $gx+(1-g)y=p$. On a hit return the same ray. Summing its n translates cancels every off-diagonal by the distinct roots. The trace inequalities are then equalities with squared diagonal norm $x^2+(d-1)y^2$. As $g\to1$, $x\to p$. This proves the infimum.

An **independent population floor** $\rho\succeq\lambda I$ with $0<\lambda<1/d$ sharpens the test. Write z for the smallest diagonal entry of $\sigma$ in the common basis. Then
$$
 p+e\ge\operatorname{Tr}\rho\sigma\ge\lambda+(1-d\lambda)z.
$$
Reject $p+e<\lambda$. Otherwise use $b=\min(1/d,(p+e-\lambda)/(1-d\lambda))$ in the error bound. For $\lambda=1/d$ require $p+e\ge1/d$. For example, an upper bound R on the largest to smallest Gibbs weight ratio gives $\lambda=1/(1+(d-1)R)$. Thus the same independent energy-span measurement would constrain both the [joint correlations](JOINT.md#necessity-and-a-finite-bandwidth-test) and the repeat experiment at a given temperature.

Run `python3 -IBS repeat.py`. The reader checks the counts and control clocks, verifies the two small thermal witnesses, and checks the return bounds at rational parameters. No dimension, entropy, autonomous frequency or independent quantum operation has been measured on the repair law by this calculation.
