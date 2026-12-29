# Can readers recover the wave rule without the clock pattern?

**Signed returns v0.1 · 2a and 2b.** Listeners around register 916 on
whole Level 4 and 1338 on bounded 202 recover the same five coefficients
without either [reference pattern](READERS.md). With fewer funds, 22 of
24 listener histories exclude any constant conversion of credit counts
in the test below. A calibrated physical duration remains open. The
final OPH law remains open.

[Reader](response.py) · [Settings and hashes](response.tsv) · [Local operation](service.py)

## One untuned opening

Each working author reports its first paid door number less one. With two
or four units, every author issues before receiving anything. The ready
door therefore supplies this value at the first issue. The independent
replay reads the actual first debit on each settled book and checks every
delivered report. The conversion from three door names to three values
and the signed memory are supplied. The contact chart is used in the
analysis alone.

Use seeds 1477 and 714919 with both priorities at both stocks. Freeze the
coefficient prediction from the [field calculation](FIELD.md) before
testing the second seed. For each run, collect complete stars for which
the author and the six peers have readings at comparisons $n-1,n,n+1$.
Require $n$ plus the chart distance to the centre plus two to fit the
radius. Compare copies at all receiving partners. This is a joint analysis
of their records. One listener alone lacks the entire star.

## Which relation do the readings select?

Test constant homogeneous relations among the six centred second
differences in the chart $(n,i,j)$. Normalize the coefficient of the
comparison difference to one. Write $H_{aa}$ for the two adjacent
values in direction $a$ less twice the middle one. In space use

$$
 H_{ij}=(H_{ii}+H_{jj}-H_{i-j,i-j})/2.
$$

For $H_{ni}$ use the difference between the centred $i$ differences one
comparison later and one earlier, divided by four for the two centred
stencils. Use the same convention for $j$. These choices define the
class being tested. The mixed time terms can use later readings at
neighbours. This part is an identification test.

In each opening the first five complete stars at the centre give an
invertible five by five matrix for the coefficients of
$H_{ii},H_{jj},H_{ij},H_{ni},H_{nj}$. Exact elimination gives

$$
 H_{nn}=\tfrac29(H_{ii}+H_{jj}-H_{ij}).
$$

Both mixed time coefficients vanish. With these coefficients fixed, only
the two earlier centre readings and the current spatial star are needed
to predict the next centre value. The relation holds on 343 stars per
Level 4 run and 512 per bounded 202 run. Overwriting the balance instead
of accumulating it violates 329 and 337 checks respectively on the two
Level 4 seeds, and 497 on either bounded 202 seed. The rows overlap.
These counts measure coverage.

## Can one count receipts instead?

For each listener around the centre take the credit at completion of
each incoming triple. The centre report belongs to that triple. Let $a,b$
be successive gaps in **that listener's** credits. Replace $H_{nn}$ by
the second derivative of the interpolating quadratic,

$$
 \frac{2}{a+b}\left(\frac{q_{n+1}-q_n}{b}
                    -\frac{q_n-q_{n-1}}{a}\right).
$$

Keep the same matched triples and the same spatial readings. A single
positive change of the credit unit can restore the relation exactly if
and only if this expression is one positive constant times $H_{nn}$
throughout, including equality at zeros. This tests that particular
sampling and interpolation, with no change in spatial matching.

At stock four all 24 histories pass. At stock two only 1011 and 919
pass on Level 4 with seed 1477 and reversed priority. Both have six
credits between successive completions. Their third partner 923 reads
gaps of 7, 6, 6, 5, 3, 6, 6 and 6. The test leaves other assignments
of time and other prescriptions for matching events open.

## What kind of geometry does that give?

For slowly varying readings the principal part has one time direction
and two space directions. Inverting its coefficient matrix gives the
quadratic form, up to scale,

$$
 dn^2-6(di^2+di\,dj+dj^2).
$$

This describes a long-wavelength response. There is a direct check on
its speed. On the regular infinite comparison lattice let the three
unit step directions $e$ make angles of 0, 60 and 120 degrees. Put
$W=\sum_e\sin^2(k\cdot e/2)$. The [recurrence](FIELD.md) gives
$\cos\theta=1-2W/9$. The long-wavelength speed is $1/\sqrt6$ in
comparison edges per comparison. For $W>0$ differentiation gives

$$
 |\nabla_k\theta|^2
 \le \frac16\frac{1-W/3}{1-W/9}.
$$

Indeed $\sum_e ee^\top=3I/2$. Apply its norm bound to the three
components $\sin(k\cdot e/2)\cos(k\cdot e/2)$ and use
$\sum_e\sin^4(k\cdot e/2)\ge W^2/3$. The bound tends to the small-wave-number
value. The [first nonzero pulse](READERS.md) can travel one whole edge per
comparison. Its front travels faster than this group speed. Thus the
quadratic form cannot be the exact causal cone of all paid signals.
It supplies neither an elapsed time along a moving clock nor a third
spatial direction.
