# The local action susceptibility and the cost of matching it

[Reader](gain.py) · [Receipt](gain.json) · [Tests](test_gain.py) · [Complementary exposures](../scatter/ECHO.md) · [Shared exposure rate](RATES.md)

**2a · A calibration independent of the spatial field.** On either completed bank, the change of a local clock contrast per unit deposited exchange action is exactly $4/k=16/\pi$ at the fair reference. The same number follows from reference fluctuations alone. Both calculations count every offered copy including an empty bank.

**2b · What must be measured separately.** An angular signal admitted by a single occupied answer has a quarter of that response. A receiver can attain the clock susceptibility by waiting for excess four, with the least possible mean number of local offers in the class below. Its gain as a spatial response requires identifying the angular reader and the action delivered per visit. A separate count distinguishes two ways of coupling the incoming reports that leave the reference unchanged.

## The local experiment

Use [fork 204](../scatter/README.md#which-records-are-compared), Level 202 v5 job `20261216-v5-r13952-02`, seed 2026120202, shot 0. The manifest SHA-256 is `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a` and the opening extract SHA-256 is `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. Add 1600534000 to 782,777,730,731,728,776,729,550 for D,B,A,C,X,Z,U,T. The opening is archived. The transports, complementary shutter interval, fair preparations, stopping tests and polar probes are simulated follow-ups. The script pins the separate [AC and XZ phases](../clockmatch/receipt.json) and [paired clock reports](../scatter/redistribution.json). A clock comparison here refers to its own written outcomes.

Transport D and B alternatives with equal shares of active probability $p$, and an even alternative with probability $1-p$, by one of the three [balanced programs](../scatter/RADII.md). Apply the two complementary exposures with no intermediate read. The generator on an exposed bank is $\phi P_{\rm odd}$ after subtracting the common $2/108$ offset, with $\phi=2k=\pi/2$. The script rechecks all seven fields and both generators including their ordered action. Earlier transport, helpers, rejected preparations and terminal analysis have separate costs.

**Which bank?** Let $W$ be the three arriving columns and $Q$ a projector onto complete pairs. Admission with one common weight for every coherent input requires $W^\dagger QW=wI$, by polarization. The complementary bank must also carry two independent odd alternatives, so each bank needs at least two of the four pairs. Enumerating all seven unordered nontrivial pair splits, only DB and AC versus XZ and UT passes for all three programs. Here $w=1/2$. At centre alone the crossed split DB and XZ would also pass. At plus the latter Gram eigenvalues are $.146447,.750000,.853553$. The uniqueness concerns these programs and whole-pair splits.

**Report on an independent copy.** Ask the four seats outside the named bank for vacancy. A hit there gives absence. Otherwise use those four vacancies as two sets of helpers to analyze X on both occupied-side pairs without resolving a seat first. The [native analyzer](../sky/sky.py) uses full exchanges to route its visits. The two compiled readers take 80 and 176 elementary visits on that branch. The code verifies the measured odd effect times $\phi$ is the exposed generator, and the local report probabilities are
$$
 P_o=p/2,\qquad P_e=(1-p)/2,\qquad P_0=1/2.
$$
Before pooling the two odd alternatives, each has weight $p/4$. A premature sharp read of position gives $(1/4,1/4,1/2)$ for every $p$ and erases the susceptibility to the input. This is a comparison shared with the opposite bank through its vacancy reports.

## Three measurements of the coefficient

Write $A=\phi\,1_o$, $Q=1_o+1_e$, and $\mathcal A=E[A]=kp$. The occupied modular gap of either odd alternative relative to even is $K(p)=\ln[2(1-p)/p]$. The reference is faithful on the occupied three-level code.

1. **Tangent.** At $p=1/2$, $-dK/d\mathcal A=1/[kp(1-p)]=4/k$. Equivalently, the occupied entropy in [Split.lean](../scatter/Split.lean) has first derivative $K(p)$ for the report family. The present result differentiates the reloaded report probabilities to obtain the susceptibility. The original complementary gate realizes the modular generator at the fixed reference. It need not implement a different modular parameter off reference.
2. **Fluctuations at one reference.** Keep $E Q$ fixed. The price variance available for redistribution is
$$
 C=\operatorname{Var}A-\frac{\operatorname{Cov}(A,Q)^2}{\operatorname{Var}Q}
 =\phi^2\frac{P_oP_e}{P_o+P_e}.
$$
Here the projection subtracts the predictable price given presence. Thus $\phi/C=(1/P_o+1/P_e)/\phi$ gives the same $4/k$. This is a probability identity without a thermal assumption. Omitting the projection gives $8/(3k)$. In an exponential tilt of the price alone the ratio $P_0/P_e$ stays two. At occupied fraction $p$ the occupancy would then be $1/(3-2p)$. The two tilts $p=7/16,9/16$ predict $.47059,.53333$. All eight measured endpoint fractions are within .00016 of $.5$. Both banks cannot change their occupancy in the same direction with a single neutral and matched offers.
3. **A held clock contrast.** Use [record-high ticks](../skyflight/README.md) before the first odd hit, and separately before the first even hit. Each missed comparison receives a fresh fair mark and increments the clock if the mark is a new maximum since launch. For success probability $u$ the tick count is Poisson with mean $-\ln u$. The difference $Y=E[T_e-T_o]=\ln[p/(1-p)]=\ln2-K$ therefore supplies the response directly. Count all absent copies as misses. This is a detection-delay contrast. No signal flight time is inferred.

| Program and bank | Reference $\phi/C$ | Held $\Delta Y/\Delta\mathcal A$ | Four-exit mean offers at reference |
|---|---:|---:|---:|
| Centre, DB AC | 5.09459 | 5.11638 | 32.010 |
| Centre, XZ UT | 5.09128 | 5.11564 | 31.994 |
| Plus, DB AC | 5.09282 | 5.11278 | 32.009 |
| Plus, XZ UT | 5.08992 | 5.12703 | 32.002 |

The tangent is 5.09296. At the two finite tilts the ideal secant is $2\operatorname{atanh}(2t)/(kt)=5.11974$ for $t=1/16$. For each price bank use $2^{26}$ offers. Hoeffding at $\sqrt{\ln(10^9)/(2\cdot2^{26})}$ on each frequency with a union over at most 500 entries, and the independent shutter angle width .03616, put all four tangent intervals inside [4.967,5.224] except with probability at most $2\times10^{-6}$. The individual bounds are in the receipt. The held clock uses $2^{23}$ episodes per question. The standard error for the change across both tilts is $\sqrt{-2\ln[(1/4-t^2)/4]/2^{23}}<.000816$ ticks. The phase and price errors are separate. Conditioning the generator price on a bank hit or charging both banks makes the mean price $2kp$, halving the reported susceptibility. This is why operator, cost window and denominator must travel together.

## A sharp cost test for a spatial reader

Use fresh identical local reports until a stopping time $T$. Let $S_T$ be odd minus even count. Absence contributes zero and costs one opportunity. A terminal bit $B$ with $q=P(B=1)$ opens a polar probe. Require $q(1/2)=1/2$. Allow arbitrary auxiliary randomness independent of $p$ and arbitrary adaptive processing of these records with a finite exponential stopping tail near the reference. Source labels outside the bank and other $p$-dependent side information are excluded.

At the fair reference the joint log-likelihood derivative is $2S_T$. The single-offer step is centred with variance $1/2$. Differentiating the stopped probability and using the stopped second moment gives
$$
 q'=E[(2B-1)S_T]\le\sqrt{E T/2}.
$$
For the [transverse Fisher comparison](../sky/METRIC.md), the length at fixed observation cost per **completed survey** is proportional to $\sqrt q$. Its logarithmic derivative at reference is $q'$. Matching $dY/dp=4$ requires $ET\ge32$. Equality forces $S_T=4(2B-1)$. The first hit of either $+4$ or $-4$ takes 32 offers on average, so equality permits no extra waits. At a fixed number $n$ of offers, majority with fair ties maximizes the slope $E|S_n|=n\binom{2n}{n}/4^n$, by representing each step as two fair signs divided by two. The maxima are 3.97946 at 50 and 4.01926 at 51. Thus a fixed budget needs at least 51. Mixing a sufficiently steep majority with a fair output suffices.

More generally stop on exiting at $\pm d$ and open on the positive side. The step odds give $q_d=p^d/[p^d+(1-p)^d]$. Disclose that answer with an independent measured clock probability $N$, otherwise give a fair answer. This gives $q=1/2+N(q_d-1/2)$ and
$$
 \partial_{\mathcal A}\ln\ell=N d/k,\qquad
 \ln(\ell_+/\ell_-)=\operatorname{atanh}\!\left[N\tanh(d\,\Delta Y/4)\right]
$$
at the reference and across symmetric tilts respectively. The four-exit reader at centre reproduces the finite clock contrast exactly. One can also charge each completed polar survey its mean stopping cost in offered copies. Swapping odd and even preserves the stopping distribution, so $ET(p)=ET(1-p)$. Dividing the polar information by this cost changes neither its first logarithmic derivative at the reference nor the finite ratio at symmetric tilts. This statement concerns the polar information available through the gate. The full preparation and controller have additional costs. The code replays every live step in batches. To test the length, independently measure a transverse signed mean at offsets $\pm1/4$, keeping blanks. Mixtures of the native X and Z poles give $(x,0,r)$ for $r=0,1/\sqrt2$. The receiver reads X, so the three probabilities are $q(1+x)/2,q(1-x)/2,1-q$. Estimate the slope and midpoint from both tilts, then the information from those three frequencies. The same gate is used on matched copies for both directions.

| Centre, DB AC | Clock prediction | Measured log length ratio |
|---|---:|---:|
| Exit one | .12562 | .12550 |
| Exit three | .37685 | .37926 |
| Exit four | .50247 | .50477 |
| Exit five | .62809 | .62591 |

At plus the gate from the independent [tallies](../scatter/redistribution.json) is .707163. Exit four predicts .34047 on the DB AC comparison and the three-outcome reader gives .33927. Direct admission counts provide a separate check. With $2^{23}$ paths per question the same bounded-mean formula with this denominator gives half-width .001112 for an admission fraction at family failure probability $10^{-6}$ over at most 500 proportions. The two tilts in an angular slope estimate can share admission noise. The admission bound concerns the counts, without an error allowance for the finite signed-slope estimate.

## Where the physical calibration stops

The [sky response](README.md#source-normalization-and-geometric-implication) calls for $h_i=N_i(4/k)c V_i$, where $V_i$ is signed visits per equilibrium fraction and $c$ is an independently normalized exposure. The experiment gives $h_i=N_i(4/k)\delta\mathcal A_i$ on the minimum-cost matched angular reader. Transferring this result requires the further comparison $\delta\mathcal A_i=cV_i$ in radians on the **receiving bank**. Taking $cV_i$ as a change in incidence instead would give $h_i=4N_i c V_i$. The two protocols agree on the unperturbed reference. A change of aperture or an extra common loss on the walk cannot identify the missing conversion.

**One discriminating measurement.** Use a unit local test increment with $c=1/4$ and transfer $t=\pm1/16$. Apply the [split protocol](../scatter/SPLIT.md) before each new offer. Retain with probability $c$, or use the separately measured reference phase to retain with probability $2c/\widehat\phi=.318412$. Replace any rejection by the fair reference. These are explicitly different couplings. Freeze the angular exit threshold at four.

| Coupling | Independent bank action difference | Admission log length ratio |
|---|---:|---:|
| Incidence | .024540 | .125267 |
| Action | .031019 | .159366 |

The nominal price differences are $2ktc=.024544$ and $2tc=.031250$. At fixed measured angle the two signed odd-frequency differences cost at most $2\widehat\phi\sqrt{\ln(10^9)/(2\cdot2^{26})}$ radians of sampling uncertainty. Even allowing the angle uncertainty, the alternatives separate. Thus on an actual relay the next comparison is the change in **odd action per offered local opportunity** at fixed signed visits, alongside the independent exterior vacancy tally. The action-normalized retention above was supplied and cannot establish that the unmodified relay makes this payment.

The response per unit local action is established on this detector. It depends on recording both occupancy and absence, and the calibrated angular match depends on the stopping rule. No proof here chooses that ruler for matter or light, establishes a common expense per primary when the probe consumes many copies, or fixes the proper-time premise of `V5Common.Split.normal`.

## Replay

From RER run the following. Add `--write` to the first command to regenerate the receipt.

```sh
mod=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skywalk
.venv/bin/python -B -W error -m "$mod.gain"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skywalk/test_gain.py
```
