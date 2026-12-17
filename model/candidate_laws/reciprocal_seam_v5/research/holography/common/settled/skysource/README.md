# A measured exchange line with the fixed receiver's entropy slope

**2a · Result.** Two neutral signals on the same v5 guide give three exchange readings in **one disjoint exposure**. In units $k=\pi/4$ the readings are $0,2,4$. The middle line, counted with its own price and compared between two probe preparations, gives
$$
 W=-kq|u|^2 .
$$
The instrument uses exchange signs, blanks and independently measured filter acceptance. No area or entropy enters the price calculation. The formula survives all ten tested directions. The full exchange price fails even a change of the output basis at fixed direction.

**2b · Implication.** At the reference of the [19-answer reader](../sky/TANGENT.md), $dS_{\rm bulk}=(\ln2/k)\,dW$ along every differentiable path of these means. The same statistics in ten filters give a scalar multiple of the Lorentz metric as a quadratic form. Interpreting those filters as physical observers of one region and that line as the weighted stress requires independent comparisons. The activation is a phase per exposure. Identifying the entire generator or a physical energy density with this statistic would overstate the test.

[Plan](PLAN.md) · [Native calculation](paired.py) · [All probabilities, counts and pins](result.json) · [Independent checks](test_paired.py)

## Preparation and records

Use [World fork 204](../sky/METRIC.md), v5 Level 202 shot 0, job 20261216-v5-r13952-02, manifest SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`. The [opening](../returns/sites.json) has SHA-256 `1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110`. The continuation is simulated. Add 1600534000 to D,B,A,C,H,J,U = 782,777,730,731,728,776,729.

1. Prepare the spare neutral on U using the [registered preparation](../sky/report.py) before choosing the trial. The four successful transfers have joint probability 0.999583115465844 on the first attempt. All nine initial positive colour choices agree. Retry on fresh copies before admitting the trial, or multiply every reported rate by this factor and add a preparation failure. The stock used here also serves the communication experiment, so compare on separate copies.
2. A BD primary gives a blank with probability $1-q$. Only AC supplies a signal. Prepare its independent signed-pole mixture with measured means $u$, apply the selected filter, and use the [permutation](../sky/sky.py) to deliver AC to DB. This frees AC. Bring the spare U to C over the verified zero-field contact. On it independently prepare the same distribution or its pole reversal, with means $v=u$ or $-u$. Apply the **same** filter again. Discard no failed tests. Signal and probe failures have separate entries. The probe is an extra supply per admitted signal, without a second primary incidence factor $q$.
3. Swap B and A. Now D,B carry the two corresponding zero rails, A,C the two one rails. Activate DB and AC together. H and J are empty. Neither the incoming setting nor the launches are read between the filters and this comparison. A sign-reversed probe is a changed known launch ensemble. No universal inversion of an unknown qubit is assumed. The Z trials need only sharp placements. The off-axis checks use separately completed [pole preparations](../sky/directions.md) with preparation costs, including the half-success X preparation, outside the exposure.
4. Use the [four-position X test](../sky/sky.py) on AC with helpers H,J. Two or zero markers in that block means equal labels on both pairs and two plus signs. For one hit, read its sign from its position, park the hit at J by complete transfers and read DB using A,C as helpers. The receipt lists outcomes as BD blank, first failure, second failure, $++,+-,-+,--$, with AC sign first. The two measured exchanges commute, so terminal sign tests read the conserved activation of the selected matching. No elapsed time is assigned to a scheduler index.

## Why the middle line works

On the six-seat, two-neutral sector there are 15 possible position pairs. All five electric readings are unchanged. The HJ field of $+1$ gives a common phase generator $1/108$ which is subtracted once for this exposure. The [registered isolated generator](../../../../../SPEC.md#release-and-detection) for the two disjoint bonds is
$$
 H_{\rm ex}=k(2I-S_{DB}-S_{AC}).
$$
Its two odd-sign events carry $2k$, while $--$ carries $4k$. On the four input words, reversing both rail pairs interchanges the two messages. Thus the projector onto the $2k$ line restricts to the antisymmetric projector $P_-=(I-\mathrm{SWAP})/2$ on the two messages. The script independently checks the terminal positions against $2G-G^2$ and $(G^2-G)/2$ for the full generator $G=H_{\rm ex}/(2k)$. The original conditional experiment in the plan reads $+-$ only and sums two visits on DB. It gives the same number because the two odd outcomes have equal probabilities here. The disjoint exposure avoids converting two visits into one duration.

Use $\rho(u)=(I+u\cdot\sigma)/2$ as shorthand for the measured axis probabilities. For a successful transfer matrix $M$ let $d=|\det M|$. On the antisymmetric amplitude $M\otimes M$ acts by $\det M$. Therefore the **unconditional** middle frequency per ready primary is
$$
 p_2(u,v)=q\,d^2\,\operatorname{tr}\big(P_-\,\rho(u)\otimes\rho(v)\big)
         =q\,d^2(1-u\cdot v)/4.
$$
Multiplying by the line's measured price and correcting only the independently measured attenuation gives
$$
 W=\frac{2k}{d^2}\left[p_2(u,u)-p_2(u,-u)\right]=-kq|u|^2.
$$
This is a signed difference of nonnegative readings. It is not the energy of either signal alone. Conditioning on double success would change the result. The two probe settings require separate repeated preparations.

**Why select this line?** Among scores of the three exchange levels with zero on an idle pair and the actual price on the first excitation, demand invariance under a common change of the outgoing rail basis. At $q=1/2,\ u=(0,0,3/4)$ the identity and a common AC turn have the same incidence. The middle frequency contrast is $-9/64$ on both. The upper frequency contrast changes from $-9/128$ to $+9/128$. Invariance therefore forces zero coefficient on the upper line. The determinant identity proves sufficiency. This selection principle concerns an invariant comparison. It does not show that gravity couples only to this line.

## Ten independently calibrated settings

The letters below act in chronological order. Use `u` for a single AC visit, `h` for a CH visit followed by an empty-H check, `g` for three CH visits followed by that check. On AC the latter two accepted amplitudes are diagonal with entries $1,(1\mp i)/2$. A failed check ends the trial. Calibrate on the six independent signed poles. If $g_0$ is the mean survival of an opposite pair and $b_i$ its half-difference then
$$
 M^\dagger M=g_0 I+b\cdot\sigma,\quad
 d=\sqrt{g_0^2-|b|^2},\qquad n=(g_0,b)/d.
$$
Thus $n_0^2-|\mathbf n|^2=1$ and $p_{\rm pass}(u)=d(n_0+\mathbf n\cdot u)$. The sign convention uses the displayed plus. No pair action enters the calibration.

| Word | $n=(t,x,y,z)$ | $1/d^2$ |
|---|---|---:|
| identity | $(1,0,0,0)$ | 1 |
| `hh`, `uuhh` | $(5/4,0,0,\pm3/4)$ | 4 |
| `uhh`, `uuuhh` | $(5/4,0,\mp3/4,0)$ | 4 |
| `uuhuuguhh`, `uuhuuguuuhh` | $(5/4,\mp3/4,0,0)$ | 16 |
| `huh` | $(9/8,1/4,-1/4,3/8)$ | 4 |
| `uhuh` | $(9/8,1/4,-3/8,-1/4)$ | 4 |
| `uuhuh` | $(9/8,1/4,1/4,-3/8)$ | 4 |

The ten symmetric quadratic evaluations are independent. Exact rational elimination in the tests gives inverse infinity norm $224/13$ and sends constant readings to the diagonal $(1,-1,-1,-1)$. Thus the **change** of the signed score has effective tensor $-dW\,\eta$ with signature $(-+++)$ if these normals are physical. All ten have $n_0<4/3$. This is a kinematic check only. No common physical ball or survey in ten frames is supplied.

The receipt checks two further ten-direction grids by ideal spinor algebra. They are the [OPH grid](../../../../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) and the gentler axial $5/4$ and mixed $9/7$ grid. The lift $[(n_0+1)I+\mathbf n\cdot\sigma]/\sqrt{2(n_0+1)}$ has determinant one. Its use is a prediction after attenuation correction, not a claim that all those ideal filters are available or see the same patch. Three additional native words `u`, `guh` and `uuuhuh` check the instrument outside the inversion.

## Controls and first variation

* At the reference, parallel and reversed middle readings are $7k/64$ and $25k/64$ after correction. At rest the measured contrast from $2^{22}$ simulated primaries per setting is $-0.2809243k$ against $-9k/32$. Bernstein's bound for each bin of probability $p$ is $\sqrt{2p(1-p)L/N}+2L/(3N)$ with $L=\log(2\cdot208\cdot10^6)$. The 208 tests include all seven categories and their odd sum. A union bound gives simultaneous failure probability at most $10^{-6}$. The propagated bounds on contrast are below $0.017k$ with exact filter calibrations. These are simulator sampling checks.
* Parallel double acceptance corrected by $d^2$ is the distinct current product $q(n_0+\mathbf n\cdot u)^2$. Its two axial Z readings have ratio $(29/11)^2$ instead of one. The full energy contrast changes from $-9k/16$ to zero under a common turn at the same normal. Marking both messages before the exposure then suppresses the middle contrast to zero in that turned basis. Filtering only the signal and dividing by its one determinant gives $-81k/128$ and $+9k/128$ on opposite Z settings.
* The [fixed receiver](../sky/TANGENT.md) uses the same signal mixture. At its reference $dW/k=-9\,dq/16-3\,dz/4=dS_{\rm bulk}/\ln2$. For a finite change, $\Delta W/k+\Delta C/\ln2=-q|u-u_0|^2$. At fixed $q=1/2$ moving $3/4$ to $7/8$ gives $W/k=-49/128$ with discrepancy $-1/128$. Reweighting admission alone by $\pm1/8$ gives zero discrepancy. The off-axis trials and both signed distributions at every setting are in the receipt.
* A blind swap on the independently prepared probe gives $W/k=-q(y^2+z^2)$, enough for the same first variation at this pole. Holding the probe ensemble fixed while moving only the signal instead gives $-3qz/4$. On the [fixed-volume path](../sky/balls.py) with $p=1-q$ the two moving launches give $dW/(k\,dp)=0.09686932$ against $0.32968466$ with a fixed pilot. Thus the successful comparison requires the same changed distribution on both supplies. This perturbation has not been generated by the primary alone.

Under the [independent thermal calibration](../skystress/README.md) $2\pi ak/\tau=\ln2$, the measured derivative gives $2\pi a\,dW/\tau=dS_{\rm bulk}$. Treating $a\,dW/\tau$ as the weighted physical stress integral remains conditional. The analyzer tests a conserved spectral contribution during one selected matching. It does not establish the energy of the complete apparatus, conservation through the switches, physical stress localization, or the ten proper surveys of [the tensor theorem](../sky/Fixed.lean).

From RER run

```sh
.venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skysource.paired
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/skysource
```
