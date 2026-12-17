# Two unlabelled waves recover a relative bearing

**2a · One appointment per wave.** At the first HY meeting the receivers
ask whether both seats are occupied. A fresh hidden rotation makes
the answer equally likely at the centre and at both displaced settings.
Send two independently prepared waves through the **same** hidden
rotation. H and Y can now estimate a squared radius or a signed inner
product using just the two yes/no answers. The opposite settings give
−.493 against −.5 predicted. Redrawing the rotation gives .005.

**2b · Scope.** The radius and bearing are those of the incoming
[angular signs](../../research/holography/common/settled/scatter/README.md).
The closed exchange carries information from the emitter through TH.
No orientation, source label or activation flag is supplied to the
receiver. The pairing of offers and the shared setting at the emitter
are essential. This result gives neither a proper distance nor a
deflection acquired during flight.

## The detector

Use the [ten registered homes](../../research/holography/common/settled/stationprobe/README.md)
of World fork 204, v5 Level 202 job `20261216-v5-r13952-02`, shot 0.
Add 1600534000 to DBACXZUTHY = 782,777,730,731,728,776,729,550,556,559.
The [receipt](paired_axes.json) pins both the manifest and the 111-home
extract. All repeated launches are simulated follow-ups on the supplied
tree after successful stock preparation and encoding.

* The emitter uses the [54-visit programs](../../research/holography/common/settled/scatter/RADII.md)
  and both complementary shutters. On activation choose DB or AC
  difference fairly. Otherwise send the XZ sum. Test activation
  probabilities 1 and 1/2. Draw this lottery independently on each wave.
* Apply the rotations below. Keep all controller records private.
  Split the local neutral once on HY and run the four registered
  layers UT/BA, CU/TH/BD, CX/HY, XZ/AC. Read H and Y at that first
  HY appointment. The last layer commutes with both questions.
  Match two fresh runs by preassigned pair number, retaining every
  joint outcome. Never select a pair by its arrivals.
* If the arriving eight-home amplitude is $v$, a double requires
  the local split to have placed the probe at Y and the incident
  neutral to enter H via TH. The probability is
  $|(1-i)v_T/2+(1+i)v_U/2|^2/4$. On the four ordered pair differences
  $d_0,\ldots,d_3$ this is $|\langle d_3,v\rangle|^2/8$.
  The rotated blanks have zero UT amplitude. Closing TH gives no
  doubles on any input.

## Rotations and what one copy loses

Index the four differences by two bits. The upper bit carries the
three angular signs. Use the [emitter's legal paired moves](../../research/holography/common/settled/scatter/path.py)
on pairs 0↔2 and 1↔3 to make $Q$. This applies the quarter exchange
$[(1-i)I+(1+i)X]/2$ to the upper bit. One internal visit on each of
XZ and UT makes $S=\operatorname{diag}(1,-i)$ on that bit.
Use chronological visits
$$
 S^j, Q, S^k, Q^3, S^{4-j-k}
$$
for a uniform choice $(j,k)$ among $(0,1),(1,1),(2,1),(3,1),(0,0),(0,2)$.
The measured upper Z pulls back respectively to $-X,-Y,X,Y,Z,-Z$.
Finally, independently per wave choose between $S^2$ and one visit on
each internal pair. These differ by upper Z up to overall phase,
so forgetting the bit removes upper coherences without changing the
double rate. On the even subspace all internal visits are trivial
and the paired moves cancel. All statements remove a common electric
phase. Each setting takes 156 extra visits. Equal visit count does
not establish equal switching work. Supply the random choices before
release, for example by fresh fair HY splits with sharp restoration,
discarding choices 6 and 7 from triples of bits before launch.

For the active mixture the three original vectors are
$u_0=0$, $u_\pm=\pm(1/2,1/2,0)$. Direct multiplication of the two
delivered columns shows that the low-bit-one block is
$(I+u\cdot\sigma)/4$. Thus with axis $n$ and activation probability $p$,
$$
 q(n)=P(\text{double}\mid n)=p(1-n\cdot u)/32 .
$$
The [integer check](test_paired_axes.py) also sums all active outer
products over the hidden choices. The result is exactly $I_4/4$ for
each program. Hence **any** subsequent one-copy experiment blind to
the supply tape gives identical active statistics. This includes
arbitrary fixed continuations with fresh local apparatus. With blanks
only the double comparison is used here. The blanks can differ on
other questions.

**Calibration control.** Always sending the first active label would
fake squared radius one at the centre. An optional independent fair
exchange of the low bit corrects even that input. Use paired moves
0↔1 and 2↔3 to make $Q_l$, turn each of AC and UT twice, then
apply $Q_l^3$. This interchanges the two low populations on the odd
code, leaving the even code alone. Averaging that operation with
identity measures the high marginal directly. The main banks use the
original fair active labels.

## Held comparison

For two programs with sign vectors $u,v$, let $a,b$ be the marginal
double frequencies and $c$ the frequency of two doubles. Conditional
independence given the axis and $E[nn^T]=I/3$ imply
$$
 3\left(\frac{c}{ab}-1\right)=u\cdot v .
$$
The activation rates cancel if positive and independent of the axis
and of each other. A repeated program returns its squared radius.
With independent axes the left side is zero. A common rotation is
a shared calibration, not entanglement. Other common noise in the
two launches could also generate covariance.

| Paired programs | Predicted | All active | Half active |
|---|---:|---:|---:|
| Centre, centre | 0 | .0023 | −.0036 |
| Plus, plus | .5 | .5119 | .4910 |
| Minus, minus | .5 | .5023 | .4983 |
| Plus, minus | −.5 | −.4926 | −.5020 |
| Plus, minus with separate axes | 0 | .0047 | .0033 |
| Centre, plus | 0 | .0098 | .0042 |

The [native replay](paired_axes.py) draws each 4×4 table in aggregate
from $2^{28}$ independent pairs. The receipt gives simultaneous
intervals using $|\sqrt{\hat p}-\sqrt p|\le\sqrt{\log(72\cdot10^6)/2^{28}}$
on 36 proportions by binomial Chernoff and the relative entropy
bound by squared Hellinger distance. Total failure probability is at
most $10^{-6}$. The all-active opposite interval is [−.553,−.431]
rounded out, compared with [−.063,.073] on the independent control.
Sampling bounds assume the calibrated gates, source mixtures and
private choices. An absolute axis would require a directional reference.

From RER run

```sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_27
.venv/bin/python -B -Werror -m "$p.paired_axes"
.venv/bin/python -B -Werror -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_paired_axes"
```
