# Two clocks on each contact of the neutral fork

**2a · Measured comparison.** On [roster 204](../transverse/forks.csv), the same strict offer supplies a neutral 4 and a charged 5. Both reach each of the four contacts beside a vacancy on fresh qualified copies. Two local visits determine both exchange durations under a common calibration, even allowing unequal, arbitrarily correlated random durations and unknown loss. A third visit and a joint reading at the two ends test the prediction. These are [v5 release calculations](clocks.py) on the [recorded preparation](../../../../../openwave/world/fork_archive.json). The archive contains no such repeated shots.

**2b · Consequence.** The duration is one exchange unit and the survival is one on both sides of the source variation. Thus neither a common change in exposure nor a common probability of blocking these contacts explains the [drop in second penetration](../relay/pair.json) from .403862330 to .366643611. The result requires the same calibration on qualified copies and the unmarked experiment. A proper-time conversion or a transverse metric calibration remains separate.

## Which copies qualify

Use the [Level 202 manifest](../../../../../cloud/receipts/level202-r13952/manifest.json), SHA-256 e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a. Add 1600534000 to A,B,C,D,E = 730,777,731,782,733. The [two-end reader](../../../../../openwave/world/fork.py) verifies incoming loads and oriented fields. E double meets A vacant. Zero electric change fixes E=5 and A=4. B,C,D enter vacant. In the archive the neutral ends at D. On fresh primary comparisons with the same zero guard it ends at each of A,B,C,D with probability 1/4. Keep both private alternatives. Supply isolation from the other neighbours.

Use the [balanced preparation](../relay/PAIR.md). After one separate AC and BD comparison with a sharp position report, either post-position on the original side occurs with probability 1/2. Outside is AC, inside BD. Retain all reports. Release EA, AB, then disjoint BD and AC. E asks on its first visit whether the pilot stayed. Use both outcomes. On calibration copies stop just before the chosen contact with a sharp reading. Keep the specified single beside a vacancy, preserve the measured link, and isolate that contact with its exterior fixed. For neutral EA use its **second** opening. The letters below specify the measured post-position before release, outside then inside.

| Contact | 4 beside vacancy | 5 beside vacancy |
|---|---|---|
| EA | A, B | C, D |
| AB | A, B | C, D |
| BD | A, B | C, B |
| AC | C, B | A, B |

All 16 selections have [positive probability](result.json), minimum .124849 conditional on the letter. A and B each count their own visits to AB, and similarly for the other partners. Use a fresh copy at each stop and ask whether the single switched ends. The intervening visits have no detector. These extra isolations are supplied. No origin compares a scheduler rank as elapsed time.

## Exact duration test

Write $g=\pi/4$, $w_j^2=g^2+(q_j^2/216)^2$ with $q_4=0,q_5=-3$, and $a_j=(g/w_j)^2$. In the two-word block the exchange entry is $-g$. The energy difference in absolute value is $q_j^2/108$ from the recorded fields. In particular a nonzero fixed link for the neutral contributes only a common phase. Squaring the traceless two by two generator gives $w_j^2 I$. The registered probability after $n$ visits is $P_{jn}=a_j\sin^2(nw_j)$.

| Single | One | Two | Three held | Two with intermediate mark |
|---|---:|---:|---:|---:|
| 4 | .500000000 | 1 | .500000000 | .500000000 |
| 5 | .499698076 | .997188556 | .495292636 | .499999818 |

**Proposition.** Work separately at each contact and on each source side. Suppose the two visits have unknown nonnegative exposures $T_1,T_2$ and transmission $0\le L\le1$. They may differ from shot to shot with arbitrary correlations. Compare the same distribution on both probes and between marked and unmarked copies. Conditional on transmission, the fixed generators accumulate exposure $T_1+T_2$ without a mark. With a mark each visit starts at a sharp end, so its switch probability is $a_j\sin^2(w_j T_i)$ in **either direction**. A lost shot never counts as a positive transfer. The two unmarked double-visit rates and both individual charged switch rates on marked copies force $L=T_1=T_2=1$ almost surely. No independence, equal increments or upper bound on duration is needed.

**Proof.** The second neutral reading saturates one. Hence $L=1$ and $T_1+T_2=2+4k$. Put $u=2w_5T_1$, $v=2w_5T_2$ and $c=\cos(2w_5)$. Both individual charged switch rates on the marked copies equal $P_{51}$. Thus $\mathbb E\cos u=\mathbb E\cos v=c$. The unmarked double rate gives $\mathbb E\cos(u+v)=2c^2-1$. Consequently
$$
 \mathbb E[(\cos u+\cos v-2c)^2+(\sin u-\sin v)^2]
 =2+2\mathbb E\cos(u+v)-4c^2=0.
$$
Equivalently $e^{iu}+e^{-iv}=2c$ almost surely. The **electric detuning matters**. Since $\pi/2<2w_5<\pi$, $c\ne0$. The two unit vectors have equal real part $c$ and opposite imaginary parts. Thus $T_i=s+\ell_i\pi/w_5$ with the **same** sign $s=\pm1$ for both visits. The charged period is irrational since $w_5^2=\pi^2/16+1/576$ and $\pi$ is transcendental. Comparing the sums gives $\ell_1+\ell_2=0$. Nonnegativity gives $s=1$, and the charged period exceeds one, so both integers vanish.

Each probe alone admits an extra full period at every integer stop. Even the neutral two-visit maximum and individual neutral switch averages admit $(T_1,T_2)=(0,2)$ or $(2,0)$ with equal weights. The charged read removes this timing ambiguity. The marked endpoint probability is $2P_{j1}(1-P_{j1})$. Under the same calibration on the next pair of visits, the independent third prediction is $P_{j1}(3-4P_{j1}/a_j)^2$.

For mean exposure $T=(T_1+T_2)/2$ in $[0,2]$, even $P_{42}\ge1-\epsilon$ bounds both $\mathbb E(1-L)$ and $\mathbb E(T-1)^2$ by $\epsilon$, using $1-\sin^2(\pi T/2)\ge(T-1)^2$. This bounds the mean of the two durations.

If each exposure is in $[0,2]$, there is a separate finite bound on their difference. Let $M_i$ count the individual charged switches per trial on marked copies, $U$ the unmarked double rate, scoring losses as zero. Form
$$
 D=4(1-c)^2-4U/a_5+8c(M_1+M_2)/a_5 .
$$
This is the preceding squared defect weighted by $L$ and averaged, plus $4(1-c)^2\mathbb E(1-L)$. The vector $e^{iu}+e^{-iv}$ lies on the line at angle $w_5(T_1-T_2)$. The squared distance of $2c$ to this line is $4c^2\sin^2(w_5(T_1-T_2))$. Concavity of sine on $[0,2w_5]$ then yields
$$
 \mathbb E(T_1-T_2)^2\le D/(c^2\sin^2(2w_5))+4\epsilon .
$$
Use simultaneous lower probability bounds in $D$ since $c<0$. The small detuning makes this much less precise than the sum test. Without a range bound, rounded data alone are insufficient. Exposure 25601 misses all six exact rates by less than .00000648. The [tests](test_clocks.py) check probabilities by full matrix propagation to $10^{-12}$ or better. The exact conclusion uses the analytic rates.

## Independent coincidence and geometric scope

On separate copies keep the five-home tree intact without a pre-arm measurement. At the first arm stops select terminal records with one stock in each arm. For post-position C or B select 5 in BD and 4 in AC. For D select the reverse. With $p=P_{51}$ the qualifying probabilities are $p^2,p^2,p(1-p)$ respectively. Each selection fixes a unique pair of incoming positions by the EA and AB exchanges. The two disjoint gates then give joint switch probability $p/2=.24984903814$ in all three cases. This tests the isolated clocks together on the interacting tree. [Replay](test_clocks.py) checks both priority orders in native address order.

For a deterministic smooth side-dependent exposure and common gain near unity, even the linearized test fixes both slopes. In units of the inside fraction, $P'_{42}=L'$ and $P'_{41}=L'/2+(\pi/4)T'$. Both vanish here. Identifying loss with a proportional projected area would therefore predict **zero** first variation on this instrument. The actual second penetration varies through the coherent crossing term in the [pilot calculation](../pilot/README.md). A clock depending on the probe, the diagnostic cut or its preparation evades the common-duration inference. A geometry changing propagation **between** contacts, or changing proper ticks per exchange unit, also evades it. A proper rim area needs a separately calibrated [light return or transverse survey](../../lapse/rim/README.md).

From the repository root run

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.optical
.venv/bin/python -B -m "$p.clocks"
.venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/optical
~~~
