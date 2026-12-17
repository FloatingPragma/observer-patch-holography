# Which OPH first-law premises now hold?

**2a · D's primary record.** At each of the [neutral forks](../relay/README.md) use all three of D's changing alternatives. The hidden exterior completions can also be counted at A and C. The four equal sharp alternatives give an instance of OPH's [finite first law](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean) on **every normalized infinitesimal redistribution** of the four probabilities. A separately measured exchange supplies the exterior variation. [Register.lean](Register.lean) verifies the algebra and calls `finite_bulk_edge_central_first_law`. [Run the check](verify.py).

Use Level 202 job `20261216-v5-r13952-02`, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [reduced-register calculation](../relay/modular.py) and [sharp trial protocol](../relay/signal.py) supply the two measured quantities. Fresh conditional preparations and the blank isolated exchange are follow-ups. The four alternatives are archived once per panel.

## The register and the tangent space

Let $x=p_B+p_D$, $q=p_A+p_C$. D first learns whether the single reached BD. If it did, D can distinguish B from D. If it did not, the two AC endings give the same D record. Grouping the two sectors gives

| Sector | Probability | Conditional entropy on the visible block at the reference | Number of exterior completions |
|---|---:|---:|---:|
| AC | $q$ | 0 | 2 |
| BD | $x$ | $\ln 2$ | 1 |

Thus the exterior entropy in the OPH register is exactly $q\ln 2$. Its derivative is $\ln2\,\dot q$. After reweighting the exterior split the conditional entropy of the actual exterior outcome can fall below $\ln2$. At the reference the difference has zero derivative. This use of the multiplicity only at a saturated reference matters on [unequal histories](../relay/REPLAY.md).

Let $(a,b,d)$ vary freely as the changes of the A, B, D probabilities. The change of C is $-a-b-d$. Then $\dot x=b+d$, $\dot q=-\dot x$. The two monitored quantities are
$$
 \dot P_{\rm pulse}=(\pi/4)\dot x,\qquad \dot F_{AC}=\dot q/2.
$$
The first is a change in isolated action on the sharp family in the [pulse convention](../stress/README.md). The second is the chance to observe an actual AC flip on a matched copy. At the uniform reference D's entropy differential is $\ln2\,\dot x$ and the full four-word modular value is $\ln4$ in each outcome. The OPH assignments are therefore
$$
 2\pi\,\mathrm{bulkPairing}=(4\ln2/\pi)\dot P_{\rm pulse},\quad
 \mathrm{centralPairing}=2\ln2\,\dot F_{AC},\quad
 \mathrm{edgeDifferential}=\ln2\,\dot q .
$$
By normalization the full modular differential is zero. The measured terms cancel. `normalized` proves `EdgeNormalization` with the logarithms of the actual multiplicities. `passes` checks `FiniteFirstLawPremises` and `balance` gives the bulk plus edge cancellation without restricting the two within-arm variations.

For the separate entropy envelope, maximize the entropy of the three-outcome record at fixed $x$. Concavity gives $(1-x,x/2,x/2)$. At $x=1/2$ the derivative in $x$ is $\ln2$. This is the local record slope in `MaxEntEnvelopePremises` and `slope`. It differs from the zero derivative of the full ceiling.

## What is still physical input?

**2b.** The edge term is in nats. Calling it a proper-area variation would put the desired measurement into the hypothesis. The [three required comparisons](../relay/README.md#three-comparisons-for-the-einstein-implication) give the exact test on the primary register. The [one-history extension](../returns/README.md) changes which regional observations are retained when the ball moves. Both still need independent geometric measurements and a common physical stress on the same cuts. The finite first-law instance alone supplies no complete Einstein register, proper duration or value for the cosmological term.

The [replay](../README.md#replay) checks the complete OPH Entropy proof body with this instance under the local Mathlib prelude. Warnings and `sorryAx` fail the check.
