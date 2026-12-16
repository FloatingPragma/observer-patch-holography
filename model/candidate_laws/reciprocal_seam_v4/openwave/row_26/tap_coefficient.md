# Which part of the four-tap reading needs electric detuning?

**The fourth lower count survives turning the electric price off.** One
earlier exchange reading resolves the sign of detuning on these controls.

[Experiment](four_taps.md) · [Integer calculation](tap_coefficient.py) ·
[Intervals](tap_coefficient.json) · [Direct sector test](test_tap_coefficient.py)

## 2a · Coefficient and clock

Use the [five holders](five_sites.py) 2967, 2964, 2996, 2984, 3028 in
path order, with the same fixed exterior and zero starting path flux.
Supply four signs independently, each selecting positive letter 1 (+)
or 2 (−), at slots 0,1,3,4. The lower 5 starts at slot 2. Count
A (01,23), B (12,34), A, B on their matched local records. Stop
independent copies once. Write [X] for the mean of X times the four
signs multiplied together. Thus the difference of the uniform positive
and negative parity means is **twice** [X].

For a lower report at slot j put Dⱼ=[1 at j]. All D vanish through
the third visit. At four,

    D = (0,−k,k,0,0),      k = p²(1−p)²/8 = .0078124431494866…

Here g=π/4, the electric term at j is d|j−2| with d=16/108,
ω²=g²+d²/4, and p=(g sin(ω)/ω)². Reversing d preserves D. Setting
d=0 increases k to its possible maximum 1/128. These are changed
generator controls. Copying the first lower location into an unread
pointer instead gives k=0.

## 1 · Only two interference terms survive

Fix a path of the lower, keeping its amplitudes coherent. On the four
ordered positives each remaining active pair acts by (I+iS)/(1+i),
S a swap. For two paths ending together, take the overlap of these
positive operations with the signed input weights Z⊗⁴/16, Z=diag(1,−1).
A relative permutation contributes zero if it has any odd cycle, since
letters must agree around each cycle. Two transpositions contribute 1/4
and a four-cycle 1/8. Expanding the turns by Gaussian integers over
powers of two leaves just these pairs through count four, each with
real overlap 1/16 (including the initial 2 in each path).

    j      paths             lower amplitudes, common phase removed
    1      22111   23321     u² v ū         u v³
    2      22112   23322     u² v²          u² v²

Here u=cos(ω)+i(d/2)sin(ω)/ω and v=i g sin(ω)/ω. On a lower bond
these are the inner stay and transfer, with outer stay ū, after removing
exp(−i(g+midpoint electric price)). Each listed path uses three inner
bonds and one outer. Hence the products have opposite signs and the
same magnitude p²(1−p)². Include both orders to obtain k. Each pair
also separates at the first visit, explaining the unread control.

## 2a · What the switch costs

On separate copies stopped at three, compare the full exchange signs
including the electric write. The only nonzero [S] is on 12,

    [S₁₂] = p(1−p) {2 Re(ūv) + Re((1−2i) exp(−id) ū²)} / 16.

Inserting S₁₂ between the paths 2211 and 2332 moves the lower, giving
overlap 1/16. Between 2223 and 2333 it exchanges two positives, giving
(1−2i)/32. Their lower amplitude products (conjugating the first)
are p(1−p)ūv and p(1−p) exp(−id) ū² respectively. On 01 the pairs
2222 with 2332 and 2223 with 2333 have the same overlap (1−2i)/16
and opposite products. All other contributions vanish individually.

Thus [S₁₂] is .003686853599 on the registered arm, .011088901214
with reversed d and 1/128 with d zero. Absolute error below .001 per
coefficient separates the three. At the A to B switch the signed
generator change is −g[S₁₂]. At four the signed electric contribution
is −d k, balanced by exchange during B. These are generator units
before the [work conversion](../../dynamics.py). They price the named
switch and terms only. No geometric response follows from this algebra.

The receipt uses 144-bit balls and outward 10⁻¹⁸ endpoints. Run from
the repository root with one BLAS thread

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m "$m.tap_coefficient"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_tap_coefficient"
~~~
