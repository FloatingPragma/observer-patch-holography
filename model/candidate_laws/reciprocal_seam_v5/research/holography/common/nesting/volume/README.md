# A volume measurement that could establish the entropy response

**2a · What 790 can detect.** On the same v5 opening two different changes in preparation produce the same increase in local entropy and exchange. The first evades every one of the monitored inner exit surveys. The second is invisible even to complete knowledge of the signed fields. A joint incoming load measurement at 790 distinguishes it.

**2b · Consequence for the volume.** At fixed proper radius an increase of entropy under fixed-volume stationarity predicts a missing volume that grows **after division by the reference sphere area**. Two independent volume measurements can test this prediction. The monitored counts on this tree fail the test. No proper calibration is inferred from them.

[Plan](PLAN.md) · [Exact local probabilities](mix.json) · [Field controls](contrast.json) · [Survey](scan.json) · [Interval certificate](certificate.json) · [Lean](Volume.lean) · [Tests](test_volume.py)

## A source and a control that preserve every single-link marginal

Use the [opening and home names](../README.md#the-registration) on v5 job 20261216-v5-r13952-02, Level 202 manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. These are exact alternatives, selected mixtures and simulated shots on the registered primary. Field 340 is the archived example. No additional large-slice run is used.

Pool the opening with $E_4=3$. There are 208 fields. This is the [local exchange team's comparison](../../../../../openwave/world/LOCAL_EXCHANGE.md). At 790 the joint incoming loads at 11 and its transfer distinguish $(12,0),(12,-3),(11,0)$ with probabilities $3/8,3/8,1/4$. At 785 the analogous contact 7 reads $(21,0),(21,4),(11,0)$ with the same probabilities. The two contacts share eight equally likely pairs of outcomes. They cannot both have two singles. The last outcome at either contact permits a sharp exchange on its terminal stocks. Keep refusals in the denominator.

Perform the following changes at the pooled reference. In both take $|t|\le 1/512$. These are probability selections on copies, with the law and instruments fixed.

1. **Crossed shift.** Move $t$ from field 346 to 340 and $t$ from 390 to 396. Keep conditional completions. The four original probabilities are respectively $1/128,3/512,1/256,3/512$. The first change turns on 11, the second turns it off. The backgrounds differ only at 7. Every individual signed marginal and the mean total electric term stay fixed. Observers can still detect a change in the correlation.
2. **Fixed fields.** Within field 346 only, shift $t/12$ each to the single placements at 7 and 11 from the single at 9. These are the [four possible locations](../../loggate/calibration/README.md) of a single recorded on the primary. Keep all signed field probabilities exactly fixed.

[Enumeration](mix.py) and [independent controls](contrast.py) give the same distribution at each contact separately in both preparations. At 11 the fraction of two singles rises by $t/12$, the unequal no-transfer frequency falls by that amount and the transfer frequency stays fixed. These changes agree even on the full joint-load, signed-change and terminal-load register of the smallest region 790,1113. At 7 the same redistribution occurs. In particular
$$
 \dot H_{11}=\dot H_7=\ln(3/2)/12,\qquad
 \frac{d}{dt}\langle K_{11}\rangle=\frac{\pi}{48},\qquad
 \dot H_{11}=\frac{4\ln(3/2)}{\pi}\frac{d}{dt}\langle K_{11}\rangle .
$$
The exchange term is the probability-weighted initial diagonal of the isolated sharp exchange on eligible copies. At 11 its input is always labels 4,5 and zero field, with diagonal $\pi/4$. An independent one-visit detector reads a charge swap with conditional probability 0.4996980763. At $t=1/512$ its unconditional gain is 0.0000813311. The simulated gains are 0.0000817233 for the crossed shift and 0.0000812832 for fixed fields, both within the two-proportion allowance of 0.00000344. For the crossed shift each marginal gains 0.0000659054 nat, while $H(7|11)$ falls by 0.0001038803 nat. The joint entropy is stationary to first order at its uniform reference. There is a finite slack beyond first order.

**Why the choice of records matters.** At fixed fields even a perfect decoder of the complete signed word has unchanged input. Any follow-up that uses only that word, an unchanged program and fresh randomness has the same law. This holds for arbitrary adaptive queries on that follow-up. The one extra Boolean at 790 asking whether its partner reported a single at contact 11 detects the source in this pool. With zero extra comparisons it is invisible. The charge-flag entropy with no incoming loads has zero response here.

**What a coherent control catches.** In the crossed shift observer 0 launches tag 5 among 1s on the tree omitting 0 and 6, and asks once at home after its 39th local visit (13 lists). The return probability changes by $-0.29200643t$. In the fixed-field shift it stays at 0.15893216. In the equal-charge control both changes vanish. Thus the same local exchange need not produce the same coherent detection. [Simulated counts](contrast.json) use independent binomial samples of size $2^{42}$ per setting with tolerance $\sqrt{13/2^{42}}+10^{-11}$. For 30 settings the simultaneous tail bound is $60e^{-26}$ before the numerical allowance, assuming independent Bernoulli trials. The new release is a probe of a matched field. It is not the spontaneous continuation of the primary stocks.

## Does the entropy calibration survive a change of preparation?

[Archive comparison](archive.py) · [Counts and hashes](archive.json) · [Seven-run census and raw replay](../../loggate/archives/README.md)

Keep the same three local outcomes. Select the first endpoint with a single of charge 0 and its partner with charge −3 in thirds, either a single or a double. Orient by the archive's endpoint order, then separately take the other order. This is a broader preparation. The named home, its earlier +3 transfer, neighbouring histories and the requirement that this be the last appointment at both ends are no longer fixed. The readings refer to the instant of the comparison. Reusing the stocks for a release would require separate matched copies.

For ready fraction $c$, the v5 probabilities on freshly repeated selected inputs are $((1-c)/2,(1-c)/2,c)$. Hence
$$
 \frac{dH}{dc}=\ln\frac{1-c}{2c}.
$$
The threshold is **one third**. More available exchanges increase this entropy below the threshold and decrease it above. The same coefficient applies to the specified stay-to-ready tangent at the fair reference. At empirical frequencies that tangent instead gives $\ln(n_{\rm stay}/n_{\rm ready})$.

| Reference | Stay | Move | Ready | Ready share | Fair-input slope |
|---|---:|---:|---:|---:|---:|
| 790 under the stated guard, exact mass units | 1,536 | 1,536 | 1,024 | 0.250000 | +0.405465 |
| Level 202, broader forward contacts | 3,803,830 | 3,804,968 | 9,893,947 | 0.565280 | −0.955765 |
| Level 202, broader reversed contacts | 3,802,217 | 3,804,127 | 9,893,720 | 0.565353 | −0.956065 |

The empirical forward slope is −0.955915. Both orientations and both dependency bands give the negative sign. These are exact selections of archived receipts, with no claim that the contacts are independent observations. The calculation reuses the verified census and checks every run manifest. The entropy derivatives are calculations on those proportions. No variation of physical volume was recorded in this archive. This control rules out transporting the positive coefficient without its preparation. It does not invalidate the local identity at 790.

## Why every monitored horizon misses the crossed shift

Use the [exit experiment](../../contraction/README.md) with one tree throughout, 0 and 6 parked, sector rooted at 1113. Let $K$ be the position transition matrix restricted to one chosen interior at the end of a list, dropping exits. For an interior-to-interior amplitude a path on the tree is unique within one list. No edge is visited twice. With one sharp tag, holding and crossing probabilities along it depend only on the edges visited at that location. Neither 785 nor 787 is inside the first four regions. Link 7 lies on a pendant branch past 1106 and off every path between their interior sites. The field there can contribute a common phase but cannot change these transition probabilities.

Consequently $K_{346}=K_{396}$ and $K_{340}=K_{390}$ separately at each of the four cuts, for each fixed tag contrast. Every distribution of interior locations before first exit, with a final undifferentiated exit, stays fixed under the crossed shift. This includes the sum of uniform launch counts and the corresponding summed entrance residence times at **any** depth. The argument pairs whole histories conditional on one field. Averaging kernels before taking powers would change the experiment. Recording the outside endpoint, changing fields between lists or retaining coherence across lists can distinguish more. The calculation also checks the full native one-list sectors at seven contrasts. Adding 785 lets a prepared +4 survey distinguish the two backgrounds at a known 11 setting.

## Deriving the test from two volumes

Suppose the observers establish a common family of smooth rest balls before the cut locus. At fixed **proper** radius $R$ let $v(R)$ be the first variation of proper volume. Write $A(R)=V_0'(R)>0$ for the reference area. The coarea identity gives $v'(R)$ for the area variation at fixed radius. Restoring the original volume requires a radial change $D=-v/A$. The fixed-volume area variation therefore obeys
$$
 a=v'-\frac{A'}{A}v,\qquad D'=-\frac aA,\qquad
 \eta D'=\frac{s-e}{A},\qquad e=s+\eta a .
$$
This is a first-order identity at finite radius. No uniform-density assumption is used. It requires proper radial calibration and differentiability in both variables. The [OPH nested-volume theorem](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean) gives the related finite sum for matched shells. Without imposing the Einstein equation we now have a test at two observed radii,
$$
 \eta[D(b)-D(a)] = \int_a^b\frac{s(R)-e(R)}{A(R)}\,dR .
$$
If the reference is flat or static de Sitter and the [positive conformal kernel](../README.md#a-necessary-and-sufficient-test-for-a-positive-radial-source) applies, $A(R)\le4\pi R^2$ and $s(R)\ge R s(a)/a$. For $|e|\le\epsilon<s(a)$ this implies
$$
 \boxed{D(b)-D(a)\ge\frac{s(a)-\epsilon}{4\pi\eta a}\log(b/a)>0 .}
$$
[Lean](Volume.lean) checks the quotient derivative, pointwise bound and integrated logarithmic inequality. With no errors, $dD/d\log R$ is nondecreasing since $s(R)/R$ and $R^2/A(R)$ both are. A single stationary radius does not imply this shell test. For a regular centre with $D(0)=0$ a positive integrand predicts a smaller volume at fixed radius. For constant stress in the flat small-ball approximation $s\propto R^4$ and $v=-Rs/(3\eta)$, recovering the [OPH coefficient](../../../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1130).

## Measurement and exclusions

[Scan](read.py) and [192-bit verification](certificate.py) use the 98 separate conditional comparisons of the [primary experiment](../README.md), distinct from the pooled intervention above. Use one fixed positive conversion from the −4 monitored count deficit $\beta_n$ to $-v$, and one stop $n$ across six radii. Every cut counts its complementary outcomes. The first two cuts pass the flat sign check on all pairs at $n=5,\ldots,32$. The larger family distinguishes a failure.

* For deadlines 1 through 3, $\beta_n(1.05)>\beta_n(1.20)$ while the reference area increases.
* For 4 through 32 the deficit at 1.20 is positive and $\beta_n(1.60)/\beta_n(1.20)<1.463$. Every common flat or de Sitter reference covering 2.40 requires an area ratio at least $3/2$. Indeed $\sin(1.60k)/\sin(1.20k)$ decreases with $k$ since $x\cot x$ decreases, and at $k=\pi/4.8$ its square is $3/2$.

Hence **all 3,136** comparisons have an outward decrease of normalized deficit somewhere. Even recomputing flat radii from the reference counts fails. For deadlines 1 through 10 some larger region has fewer counted sites. At deadlines 11 through 32 the inferred radii increase, yet the normalized deficit decreases on some interval. Opposite charge gives the opposite inner sign and equal charge is blind. These statements exclude a common scale on the named test with a positive resolved entropy throughout the shell. They leave other instruments, negative or mixed stresses, and other clock calibrations open.

For the fixed-field preparation above the limitation is stronger. Every geometry inferred solely from signed fields has zero area response. If the two-home entropy were the physical source, stationarity at that ball would instead require $\eta a=-\ln(3/2)/12$. If it is only an information diagnostic, the corresponding regional and stress premises remain to be identified. Extra load records already distinguish the alternatives. A [proper survey](../angular/README.md) and [independent clock check](../optics/README.md) must establish the metric change. The data warrant no change to World coordinates.
