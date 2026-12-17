# One charge contrast, measured again at arbitrarily late visits

**OW-04 · 2a.** In each of [twelve reconstructed paths](field_sites.json),
the home that first reports the distinct charge can distinguish two
releases with identical initial charge profiles. In the first the
excitation evolves freely. In the control the holders copy its location
after each active layer and discard the answer. On eleven three-home
paths, **in every nine consecutive positive list counts** at least one
home-return probability differs by more than **0.020**. On the five-home
path the bounds are **25 counts and 0.0128**. The same bounds hold for
every phase of the prepared two-position launches below. The argument
covers arbitrarily late starts without iterating a rounded propagator
to that age.

[Reader](field_release.py) · [Native comparisons and interval proof](test_field_release.py) · [Site checks](field_sites.py) · [v5 release](../../SPEC.md#release-and-detection)

## The observer's field

Use the [Level 202 manifest](../../cloud/receipts/level202-r13952/manifest.json),
v5 job `20261216-v5-r13952-02`, shot zero, SHA-256
`e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a`.
The seven receivers' opening records register each name in the four
World charts. Keep the separate terminal load, charge, link and contact
reports. The opening journals alone do not say which charge was there.
The table is a selected sample. [Site verification](field_sites.py)
distinguishes local uniqueness in the extract from the optional
full-overlap census.

In each view use the registered spatial cell of each home as a field
position. All path homes are single. Every enrolled exit ends at a
double outside the release, and abstentions provide no contact. Include
every internal contact. A list repeats their recorded priority order,
disjoint visits grouped as in the release law. A local observer counts
matched contacts and waits from the chosen release record. Stop after
a complete list on each fresh copy. These counts do not turn receipt
order into a global time. No pulses or further source selections occur
after launch.

Write $h$ for the distinctive home, $q_t$ for its charge and $q_b$
for the common background, in thirds. At cell $x$, the local response
$(q(x)-q_b)/(q_t-q_b)$ is zero or one. Exactly one response is one
on every complete readout, at every layer. Its frequency is the field
intensity $p_x$. The programme returns these probabilities in the
archived key order, so re-expressing the cells in another receiver's
coordinates moves the same readings together.

**1 → 2a · Why the field equation is exact here.** For each possible
position $x$ the joint link values are forced. Crossing an internal
edge reverses the previous increment when retraced. Thus only the
unique path from $h$ to $x$ carries nonzero field, of magnitude
$|q_t-q_b|$. In orientation $i$ to $j$ the field changes by the
new charge at $i$ minus its previous charge. Every internal link starts
at zero. Exterior values, some nonzero, stay fixed. Use the v5 internal
generator, including its electric term even on waiting links. For
active contacts $L$ the exact equation is

$$
 H_L=\mathrm{diag}_x\!\left[\frac{(q_t-q_b)^2}{108}\,d(h,x)\right]
 +\frac{\pi}{4}\sum_{ij\in L}
 (|i\rangle-|j\rangle)(\langle i|-\langle j|),
 \qquad \psi'=\exp(-iH_L)\psi .
$$

Here $d$ counts edges on this path. The background single is uniquely
4 or 5. A swap away from the tag acts identically and a swap touching
the tag exchanges two dressed position columns. The positive tag may
have any of three unobserved colours. The same position operator acts
on each, so a common hidden colour or mixture makes no difference.
A colour record that distinguishes the two launch positions would
change the comparison. The tests check **32 native sectors**, every
layer and all eligible neighbours, against [Sector](../../dynamics.py).

## Two preparations and a control

The sharp input is $|h\rangle$ on fresh copies of the archived terminal
configuration. Each $|x\rangle$ includes its links. The optional prepared
input is $(2|h\rangle+e^{i\theta}|k\rangle)/\sqrt5$ for an eligible
neighbour $k$. The second column is exactly the reciprocal exchange of
the first, preserving the same exterior and charge balance. Preparing
their coherent sum with the same unobserved records is supplied. It is
not inferred from a sharp archived outcome. In both arms initialize
the same input. The control copies the location **after** each layer,
including the first, with no initial copy. Tracing those copies removes
the off-diagonal position terms.

For case 0, in the order 1512738930, 1512738942, 1512738943, the sharp
first-list frequencies are $(.500004,.499996,0)$ in both arms. At
list two they are $(.129996,.620007,.249996)$ free and
$(.375003,.375001,.249996)$ copied. Across all twelve sharp examples
the copied home rate exceeds the free one by more than .045 at list
two. Both arms preserve the same inventory. The contrast tests phase
memory in motion, beyond that inventory check.

## The late-window certificate

Let $m$ be the path size, $U$ the full list of ordered turns, and $D$
the product in the same order of their entrywise squared magnitudes.
After one list the copied location law evolves by $D$, including when
the first layer had coherent input. The characteristic polynomial
$C$ of $D$ therefore annihilates its sequences at all list counts
$n\ge1$ by Cayley–Hamilton. It also kills constants since $D$ is
stochastic.

Write $z_i,P_i$ for the distinct unit eigenvalues and projectors of
$U$. The home rate is the squared modulus of $\sum_i a_i z_i^n$,
where $a_i=\langle h|P_i|\psi_0\rangle$. To retain one ordered pair
$i\ne j$ put $r=z_i/z_j$ and form

$$
 Q(t)=C(t)\prod_{k\ne l,\ (k,l)\ne(i,j)}(t-z_k/z_l)
     =\sum_{b=0}^{m^2-1} Q_b t^b .
$$

Apply these coefficients to the difference of the two home rates
over counts $n$ through $n+m^2-1$. The result is
$a_i\overline{a_j}r^n Q(r)$. Hence the largest absolute rate
difference in the window is at least

$$
 |a_i a_j|\,|Q(r)|\,/\sum_b |Q_b|.
$$

The [192-bit interval test](test_field_release.py) constructs the
turns from the native integer link readings and permutations. It
finds a pair exceeding the stated bounds for each path and neighbour.
For the sharp case $|a_i|=|(P_i)_{hh}|$. For every fixed launch phase
the reverse triangle inequality gives
$|a_i|\ge |2|(P_i)_{hh}|-|(P_i)_{hk}||/\sqrt5$.
This tests the continuum of phases. The test does not average over
unknown fluctuating preparations. Absolute rate errors at most .006
per arm still leave a positive separation at some stop of each
window. No finite-shot precision is assumed.

**2b · Scope.** The registered homes, eligibility, chart cells and
ordered comparisons come from the world records. The continuing
releases and controls are simulations. The equation is exact on these
paths embedded in the reconstructed world. It supplies no independent
three-dimensional continuum limit, proper metric or evidence that a
different background with several unresolved colours obeys this
one-position equation.

From the repository root, the first command emits sharp and copied
frequency arrays at list counts 0 through 24. For prepared comparisons
call `readings(case, theta, partner=k, copied=False, stops=24)`.
The phase is in radians and $k$ indexes `case["keys"]`. The default
partner is the first incident peer by priority.

~~~sh
p=model.candidate_laws.reciprocal_seam_v5.openwave.row_04
python -B -m "$p.field_release"
python -B -W error -m pytest -q -p no:cacheprovider --pyargs "$p.test_field_release"
~~~
