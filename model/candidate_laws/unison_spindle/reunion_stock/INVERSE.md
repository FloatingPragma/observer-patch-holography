# How much can the same observer recover?

**2a · Third and fourth correlations recover all the marginal
derivatives on these five preparations under the specified class
of changes.** The recovery uses derivatives of a probability law.
On a single reading, even the best classifier of the two nearby
alternatives below is limited to less than 50.03% success at
equal odds. The uncompressed transactions supply information
that this measurement loses.

[Follow-up](CUBIC_PLAN.md) · [Matrix tests](moments.py) ·
[Bounds](moments.json) · [Single-reading comparison](resolution.py) ·
[All estimates](resolution.json)

## A finite inverse

Take the [measured channels and probability family](MOMENTS.md).
The unperturbed conditional law is a product of binary choices
with probabilities $p_i$. The unknowns are marginal derivatives
$r_i$ and pair changes $T_{ij}$ for $i<j$. No independent change
in associations of three or more inputs is admitted. The
coefficient of the infinitesimal change in the probability of
a word is its reference mass times $H$ from that construction.

For a detector direction $z$, put $x_i=d_i\cdot z$ and let $K$
be the log moment generating function of $Y\cdot z$. At the
product reference,

$$
 \partial_t K(u)=\sum_i r_i f_i(ux_i)+
   \sum_{i<j}T_{ij} f_i(ux_i)f_j(ux_j),\qquad
 f_i(y)=\frac{e^y-1}{1+p_i(e^y-1)}.
$$

Indeed, inserting $(X_i-p_i)/v_i$ under the exponential and
dividing by its unweighted expectation gives exactly $f_i$.
The fixed offset and independent fixed noise cancel. Put
$a_i=1-2p_i$, $b_i=1-6v_i$, $c_i=a_i(1-12v_i)$.
The first four derivatives of $f_i$ at zero are $1,a_i,b_i,c_i$.
Write $L_i(z)=\sum_{j\ne i}T_{ij}x_j$. The third and fourth
cumulant derivatives are therefore

$$
 K'_3(z)=\sum_i \left[b_i r_i x_i^3+3a_i x_i^2 L_i(z)\right],
$$

$$
 K'_4(z)=\sum_i x_i^3 U_i(z)+
      6\sum_{i<j}a_i a_j T_{ij}x_i^2x_j^2,\qquad
 U_i(z)=c_i r_i x_i+4b_i L_i(z).
$$

A third cumulant is a centred third moment. The fourth is a
centred fourth moment less three times the squared variance.
Directional measurements encode the joint cumulants by
polarization.

1. Determine the linear forms $U_i$ from the fourth response
   by separating the polynomials $x_i^3 z_j$ and $x_i^2x_l^2$.
   The latter are needed only for distinct indices with
   $a_i a_l\ne0$.
2. All five allowed values of $p_i$ have $b_i\ne0$. Subtract
   $\sum_i 3a_i x_i^2 U_i(z)/(4b_i)$ from the third response.
   The [identity](Response.lean) $4b_i^2-3a_i c_i=1$ leaves
   exactly $\sum_i r_i x_i^3/(4b_i)$.
3. Separate the cubes and recover each $r_i$. Only at this
   last stage use $s^\top r$ to read the entropy derivative.

**The input is the response of the field distribution.** The
reference probabilities and channel calibration are supplied
by the measured preparation and the law. The inverse takes no
hidden locations as answers. The derivative cannot be estimated
exactly from one history. A different reference or higher
associations require a separate inverse.

## Which finite matrices have enough rank?

Use the 8 electric components at L2 and 16 electric and loop
components at L3. [The calculation](moments.py) changes basis
for conditioning and divides each form by its own length.
Test the cubes in the directions of the normalized forms.
Test the quartic terms on a deterministic Halton grid. These
are evaluations of polynomials, never extra measurements.

| Sphere | Cubic matrix size | Quartic matrix size | Upper bound on fourth inverse residual |
|---|---:|---:|---:|
| L2-826093 | 14 | 115 | $7\times10^{-11}$ |
| L3-1804 | 25 | 455 | $1.1\times10^{-10}$ |
| L3-2804 | 35 | 626 | $1.1\times10^{-9}$ |
| L3-3804 | 27 | 523 | $3.2\times10^{-9}$ |
| L3-41004 | 35 | 638 | $1.1\times10^{-10}$ |

With the [finite calibration](calibration.json), reconstruct
the gate products and polynomial matrix $A$ by interval
arithmetic. For the proposed floating inverse $B$, verify
$\|BA-I\|_\infty<1$ by interval row sums. This implies
invertibility. [All cubic residuals](moments.json) are below
$2\times10^{-15}$. The direct implementation of the inverse
recovers the five missing directions with maximum absolute
coordinate error below $4\times10^{-12}$. On L2-826093
a [separate sum over all 16,384 words](test_reunion.py)
checks the first two moments, entropy and inverse without
the cumulant derivative formula.

## A single measured answer

The [reader](resolution.py) forms the observed two-channel
vector once. It computes the offset using the first settings,
unselected transactions and selected incoming loads, with all
intermediate choices omitted. For a direction with centred
answer $y$ and reference cumulants $k_2,k_3,k_4$, use

$$
 A_3=y^3-3k_2y-k_3,\qquad
 A_4=y^4-6k_2y^2-4k_3y+3k_2^2-k_4 .
$$

These are the third and fourth derivatives at zero of the
sample exponential divided by the reference moment generating
function. Their expectations on the affine probability path
are exactly $tK'_3,tK'_4$. Applying the inverse gives an
unbiased statistic for the **linear term** $t\,s^\top r$
in that family. The actual readings are from the reference
law. No alternate measurements enter.

This inverse amplifies noise severely. If its highest term in
whitened Gaussian errors is $\sum_j h_j(u_j\cdot Z)^4$, the
degree-four orthogonal component alone has variance
$24\|\sum_j h_j u_j^{\otimes4}\|_F^2$. Lower degree terms
cannot reduce that variance. Across the five cases the
[one-reading estimates](resolution.json) range in absolute
value from $3.45\times10^8$ to $1.84\times10^{14}$ nats.
Even the smallest calculated standard deviation floor is
above $8.8\times10^8$ nats while the linear term is below
0.02 nat. These unstable estimates have no interpretation as
absolute entropies. Their numerical sizes depend on the
choice of inversion. The next bound applies to every reader
of these channels.

## What even an optimal decision would miss

Compare $+t$ and $-t$ at equal prior odds, with $|t|$ at
most the admissible radius of the reported direction. Hide
the original choices, one-sided settings, selection variables
and outside reports that disclose them. Whiten the additive
meter noise and subtract the common mean. A word gives a unit
Gaussian shifted by $u_X=\Sigma^{-1/2}D^\top(X-p)$.
Let $f_t$ denote the mixture density and $\phi$ the standard
Gaussian density. The cross integral of two shifted densities
divided by $\phi$ is $\exp(u_X^\top u_{X'})$, by completing
the square. For an independent copy $X'$ this gives

$$
 \int\frac{\dot f^2}{\phi}
  =\sum_{m\ge3}\frac{\|\mathbb E[H u_X^{\otimes m}]\|^2}{m!}
  \le \mathbb E[H^2]\,\mathbb E\|u_X\|^2 R^4 e^{R^2}/6 ,
$$

where $R$ bounds $\|u_X\|$ for every word. The first three
terms vanish by normalization and the two preserved moments.
Use Cauchy–Schwarz followed by $\|u_X\|^{2m}\le
R^{2m-2}\|u_X\|^2$. The total variation distance is at most
$|t|$ times the square root of this bound. Optimal success
is half of one plus total variation.

For a check independent of the numerical whitening take
$\Sigma\succeq1.49 I$ in these calibrated coordinates.
The ideal electric covariance is $1.5 I$. The angular loop
vectors have unit norm in the mass metric with weights at
most one, giving at least $39/25$ for the other block.
[The interval check](interval.py) uses leading principal
minors to certify an upper bound $b$ for $\|D\|_2^2$. Take

$$
 R^2=\frac{b\sum_i\max(p_i,1-p_i)^2}{1.49},\quad
 \mathbb E\|u_X\|^2\le\frac{\sum_i v_i\|d_i\|^2}{1.49},\quad
 \mathbb E[H^2]=\sum_i r_i^2/v_i+\sum_{i<j}T_{ij}^2/(v_i v_j).
$$

The [largest ceiling from this calculation](interval.json) is
below 0.000569 in total variation on the five primary cuts.
Keeping the [fourth moment](AREA.md) improves it to 0.000246,
hence accuracy below 50.013%. This is a bound for these particular
nearby alternatives and supplied noise. More of the observer's
history, different preparations or many repeated trials could
distinguish them. No bound on a reader with access to the
uncompressed transaction history is claimed.
