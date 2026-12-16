# Two identical solo flights give different crossing rates

**Every single-packet position probability agrees through write 48 for two choices of launch phases. When released together, the lower passes the colour in .78953025 of trials on one launch and .50265045 on the other.** The same signed contact coefficient predicts both. A finite packet calculation also recovers a crossing rate of .30878182 at a third scale, where treating every encounter as completed would give almost six times the strength.

[Terminal probabilities](native_scattering.json) · [Calculation](native_scattering.py) · [Checks](test_native_scattering.py) · [Two-colour wave comparison](mixed_probe.md)

## 2a · What the holders compare

Use a prepared path of 192 positions numbered 0…191. Even links act first, then odd, repeating. Match continuing local writes from release, waits included. At 48 compare the position i reporting the lower 5 and j reporting colour 2 among colour 1. Count two events, \(1\le i-j\le8\) and \(i-j>8\), over **all** attempts. On independent solo trials replace 2 by 1 and launch the lower on the left or the right. The solo comparison draws i and j from those two separate sets of reports. No intermediate reading occurs on a trial. These are simulated follow-ups with a supplied path, packet phases, compensators, matched counts and position detectors.

In thirds each oriented link k→k+1 carries +2 for k<i and −2 otherwise. Charge minus outward flux is −1 at each end and +1 elsewhere. Swapping the lower changes exactly the crossed sign. Keep these fields coherent. Copying the link to a pointer would reveal position. The [registered price](../../SPEC.md#the-local-comparison) is 4/108 on **every** link whatever moves, as in the [five-site test](../row_26/quiet_price.md). The common phase drops out. Every active turn is \(T=aI+bS\), \(a=(1-i)/2,\ b=(1+i)/2\), with i in these amplitudes the imaginary unit.

For labels x and −x prepare f on 60…85 and g on 108…133. At each start put the [pilot spinor](mixed_probe.md) \((1,u)\) with \(u(x)=(x-a)/(x+a)\) on twelve cells j=0…11, weighted by
\(\sin^2[\pi(j+1)/13]\, (u/\bar u)^j\). Subtract its copy translated one cell right and normalize. The packets have zero sum. Neither front can reach a wall by 48. For x=1 and 1/2 the spinors obey \(u(1/2)=-\bar u(1)\), also for the opposite labels. Staggered conjugation \(Jf_k=(-1)^k\bar f_k\) takes one launch to the other. Each single step obeys \(TJ=-iJT\) in the interior. Thus every solo address probability agrees at every stop. At a shared contact the two positions have odd total parity on both orders and there is only one turn. The two independent phase rules fail there. The crossing difference excludes a rule predicting these joint rates solely from the individual position laws.

## A finite two-packet identity

Before the first layer define F from f by
\[
 F_k-F_{k+1}=c_k(f_k+f_{k+1}),\qquad
 c_k=a\ \text{on active links},\quad c_k=-b\ \text{otherwise}.
\]
Use zero outside the packet. This works since the differences sum to zero. Equivalently \(2 F_j=(-1)^j f_j+i(\sum_{k<j}f_k-\sum_{k>j}f_k)\), a Hermitian map. Define G from g in the same way. Propagate all four as singles. The relation persists as the layer switches. On an active bond the difference gains −i. Across an inactive bond the difference after its neighbours act is
\(-b(f_k+f_{k+1})+ab(f_{k-1}+f_k+f_{k+1}+f_{k+2})=a(f'_k+f'_{k+1})\).

Form \(C=F\otimes g-f\otimes G,\ W=f\otimes g-g\otimes f\) at each stop. For the auxiliary unnormalized launch \(C+i f\otimes g\) the exact two-body amplitude is
\[
 U_{ij}=\begin{cases} C_{ij}+iW_{ij}&i<j,\\ C_{ij}&i>j.\end{cases}
\]
Initially the reversed region is empty. Separated contacts propagate each product independently. At neighbouring active sites l,r the difference rule gives
\(C_{ll}+C_{rr}-C_{lr}-C_{rl}=-2aW_{lr}\).
Consequently \(C'_{lr}=a C_{lr}+b C_{rl}-a W_{lr}\), likewise with the two C entries interchanged for \(C'_{rl}\) and the **same** last term. Since \(W'_{lr}=-iW_{lr}\), both amplitudes obey precisely one shared turn. This proves the formula before wall influence, including overlapping packets and both dispersion branches.

On a single wave F=xf by the spinor ratios. For a difference d of two labels, the outgoing coefficients for unchanged and exchanged letter orders are therefore \(-i/(d+i)\) and \(d/(d+i)\). This gives the [same phase action](three_wave.md) by a position calculation. The finite test below requires no narrow-band or scattering-time limit.

## Recover the coefficient without launching the assumed answer

Write \(F=m f+s h,\ G=n g+t k\) by orthogonalizing and normalizing, and \(d=m-n\). Use **only product launches**. For each side the four shapes are the two basis elements, their normalized sum and their normalized sum with relative phase i. For each gap bin let P be the 4×4 table of joint release rates and Q the table from independent solo draws. The four local projectors span the Hermitian matrices. Expand the outer product of
\[
 (d+i\gamma,-t,s,0)
\]
in the sixteen product projectors in the basis fg,fk,hg,hk. Denote its real coefficients by \(c_{ab}(\gamma)\). These use the prepared shapes alone. The crossed part of the identity predicts
\[
 \sum c_{ab}(\gamma)P_{ab}=\sum c_{ab}(0)Q_{ab},\qquad \gamma=1 .
\]
To **measure** γ use x=1 only. Treat γ and its square as two unknowns. The two residual polynomials have rows

    constant         γ            γ²
    −.11577941    .04180982    .07396958
    −.67119070   −.04436996    .71556066

The last two columns have determinant .03319949. The answer is (1,1). The sign is resolved relative to the supplied phase reference. At each other pitch reserve both bins of the plain fg input. Solve for those two frequencies using the other product settings and solo rates. The tests mask both held cells before forecasting.

| x | Left carrier pitch, radians/cell | Crossed total | Apparent strength from one plane wave | Largest held bin miss with extra sign |
|---:|---:|---:|---:|---:|
| 1, calibration | 2.21430 | .78953025 | 1.03262 | — |
| .5 | −2.21430 | .50265045 | .99471 | .08004 |
| 1.5 | 1.41725 | .68144786 | 2.05114 | .32957 |
| 2 | 1.03829 | .30878182 | 5.98469 | .15531 |

The naive inversion uses \(2x\sqrt{1/P_{\rm cross}-1}\). The finite relation instead predicts each held v4 bin to within \(10^{-11}\) in the replay. Multiply a shared 52 turn in either order by −1 as a changed-law control. Every solo reading stays fixed. Even using the changed remaining pair rates, the v4 forecast fails. At fixed γ=1 and launch calibration, each prediction costs less than \(4.8\epsilon\) if every pair frequency has error at most ε and each solo distribution has total variation error at most ε. The other pair coefficients divided by the held coefficient have absolute sum below 1, the solo coefficients below 1.9 and each solo product costs at most 2ε. At ε=.01 the control misses remain resolvable including the held frequency error. This budget assumes the theoretical coefficient. Inferring γ from noisy calibration trials incurs additional error.

**Scope.** The interaction changes actual charged positions. The compensating field makes the entire test insensitive to the coefficient of electric energy. A genuine running electric strength, physical momentum, absolute duration and charged production threshold remain undetermined. The pulse menu and clocks do not follow from an archive.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_23.native_scattering` from the repository root.
