# A charged first arrival measures a sum of resistances

**OW-23 and OW-26 · 2a.** A single detuned contact can make the
coefficient of a putative inverse-range signal *rise* with distance.
On the same trials the receivers can separately recover the electric
price at each intervening link. It stays constant. The last link's
price never enters.

[Calculation](resistance.py) · [Both paths](resistance.json) ·
[Tests](test_resistance.py) · [World survey](../../research/holography/common/settled/walk/README.md)

## Measurements and scope

**2b.** Use the surveyed ten homes starting at 1557806147 and eight
starting at 1600534550 (fork 204). The [survey reader](../../research/holography/common/settled/walk/survey.py)
checks the openings on Level 202 v5 job `20261216-v5-r13952-02`,
shot 0, [manifest](../../cloud/receipts/level202-r13952/manifest.json)
SHA-256 `e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The range unit is one interval between adjacent contacts. The ten-home
ruler is restricted to the isolated path, with the 1–6 shortcut parked.
On the fork extension all seven receipt counts advance by one per step.

Number seats from zero, orient link $i$ from seat $i$ to $i+1$.
On fresh simulated [release](../../SPEC.md#release-and-detection)
copies put a single tag at seat zero against identical singles or
vacancies. Supply the integer initial links $E_i$ and hold the
corresponding exterior fixed within each trial. An arbitrary profile
may require exterior charges or fluxes. The proof covers the prepared
finite tree, without asserting a sphere extension for every profile.

Monitor every marker location sharply on the registered repeated layers.
A failure to leave on the first source visit is a miss. After departure,
stop at the first incoming reading on link 0 or link $r$, **before**
it acts. Record $F_r$, hits at $r$ divided by all attempts.
A receiver needs to distinguish the tag from the background, including
when both have load one. No receiver clock interaction is assumed.

## The all-count answer

Let $q$ be tag minus background charge in thirds. With the tag at $j$,
link $i$ reads $E_i-q\,1_{i<j}$ by the exchange update. The two tag
positions on an active contact differ in that one field only. Other
active swaps fix identical backgrounds. All spectators and idle prices
therefore contribute only a common phase to this two-order block.
With $g=π/4$, $χ=1/108$ per matched write, the probability to continue
in the incoming direction from **either** side is

$$
d_i=χ(q²-2qE_i)/2,\qquad
w_i²=g²+d_i²,\qquad p_i=g²(\sin w_i/w_i)^2,\qquad
ρ_i=(1-p_i)/p_i .
$$

The next encounter is the other contact at the selected endpoint.
A failed hop reverses direction. The wait length drops out once location
is copied. Here $0<p_i≤1/2$ for every integer field. Sinc decreases
from $g$ to $π$ and beyond $π$ its magnitude is at most $1/π$.
A zero would require the rational $d_i²=(k²-1/16)π²$ for integer
$k≥1$, impossible. Thus a straight sequence has positive probability
to reach a boundary in at most $r$ encounters from any interior input.
The finite walk stops almost surely.

Write $a_i,b_i$ for hit probabilities arriving at contact $i$ from
left and right, with $a_r=1,b_0=0$. At each interior contact

$$
 a_i=p_i a_{i+1}+(1-p_i)b_{i-1},\qquad
 b_i=(1-p_i)a_{i+1}+p_i b_{i-1}.
$$

Hence $a_i-b_{i-1}=a_{i+1}-b_i=a_1$ and
$a_{i+1}-a_i=ρ_i a_1$. Summing gives the conditional transmission
and the unconditional reading

$$
 T_r=a_1=1/D_r,\qquad D_r=1+\sum_{i=1}^{r-1}ρ_i,\qquad F_r=p_0 T_r.
$$

Neither the detector link nor any more distant field enters.
The code independently solves for absorption by **seat and layer**
with full [native release matrices](../../dynamics.py), including waits.

## What would look like a mass gradient?

If a separate clock obeyed $1-N_r²=F_r$ as in the
[neutral proposal](../row_26/ARRIVAL_PLAN.md), the inferred coefficient
of $1/r$ would be $M_r=rF_r$ (up to a fixed conversion).
Always $M_r≤p_0≤1/2$. Its next change has the sign of
$D_r-rρ_r$. A uniform resistance greater than one gives a decrease
toward $p_0/ρ$ on extended lines. Adding a high resistance near the
source followed by fair contacts gives an increase after that contact.

| Tag 5 among 1, $q=-4$ | $M_1$ | $M_2$ | $M_6$ |
|---|---:|---:|---:|
| Uniform $+3$ | .494063 | .488196 | .484362 |
| Uniform $-3$ | .499761 | .499523 | .499364 |
| $E_i=i-2$ | .500000 | .499761 | .495641 |
| All $-2$ except $E_1=5$ | .500000 | .488416 | .496078 |

Both schedules give these numbers. The last row climbs to .497053
at contact 8 on the longer line. The controls also cover both signs of
a single crossing vacancies. This measures transport. A charged signal
need not trigger the neutral counter in the same way, nor does contact
distance by itself set proper radius.

## Infer the price without reading the intermediate fields

From arrival rates alone $p_0=F_1$ and
$ρ_i=F_1(1/F_{i+1}-1/F_i)$ for interior contacts. In one arm even
complete monitored histories cannot separate $E_i$ from $q-E_i$.
Use a neutral 4 among vacancies for $g=\arcsin\sqrt{F_1}$ and assume
the same exposure on all contacts, $w_i≤π/2$. Invert the decreasing
hop formula for $d_i²$. Repeat with every oriented initial field
shifted by $-1,0,+1$. Each shift changes only the two end imbalances.
Writing $l,m,h$ for the three squared detunings at a given contact,

$$
 χ_i²=(l-2m+h)/(2q²),\qquad
 E_i=q/2+(h-l)/(4q²χ_i²).
$$

This tests the quadratic price family, with $qχ_i≠0$.
The defect trial gives $|χ_i|=.00925925926$ at all eight or six
accessible contacts. Transfer just the source price and the recovered
integer profile to the held shift $+2$. At contact 6 this predicts
.0818855252 on both paths and at contact 8 it predicts .0615948136.
All held probabilities agree within $10^{-12}$ numerically.

For absolute rate errors $ε=10^{-8}$ on these input probabilities,
all measured and perturbed $F$ exceed .05. Reciprocal differencing
gives $|δρ|<430ε$ and hence $|δp|<110ε$. Neutral inversion costs
$1.1ε$ in $g$. On this branch the slope magnitude with respect to
$d²$ is at least $4g²/(3π²)>.08$, using
$\sin w-w\cos w=\int_0^w t\sin t\,dt$. Changing $g$ costs at most
twice its error in probability by unitary perturbation. Clipping at
the zero-detuning maximum therefore gives $|δ(d²)|<1500ε$.
The two differences above give $|δ(χ_i²)|<.0000019$ and
$|δE_i|<.17$, enough for integer recovery. These are precision
requirements on simulated follow-ups. Common gain drift, unmonitored
interference, frequency aliases and the physical scale of a running
coupling remain outside this inverse.

Run from the repository root

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.action
.venv/bin/python -B -m "$p.resistance"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_resistance"
~~~
