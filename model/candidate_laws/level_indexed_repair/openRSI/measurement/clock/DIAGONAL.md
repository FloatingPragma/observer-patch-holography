# Two more comparisons from the same six records

**2a and 2b.** The [five sharp comparisons](EXPOSURE.md) alone admit a description in which the two transverse observables $X,Y$ commute. Keeping the same six entries, two simple comparisons now exclude that description. In a positive matrix calibration that identifies **all equal public mixtures** the exact result is

$$
 \left\|(XY+YX)/2\right\|\le1/24 .
$$

This bound is sharp even after including every binary partition of the six entries whose **pooled** answers pass the calibration test below. The result uses neither the separate [tilted preparation](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/PROOF.md) nor a sampler for its ticket weights. The tilted preparation, when available, proves exact anticommutation under its own hypotheses.

## Which facts are compared?

U and V form the [list of six answers](EXPOSURE.md#which-records-give-the-transition-counts) on one marked F release. The codes are $1,2,5,6,7,7$. The last two answers differ by whether both paid or neither did. The [replay of the two payment books](exposure.py) verifies this on 256 releases. The buyer at 1028 or 32674306 separately measures sign columns $g(v)$ on the third receipt, relative to setting zero, on copies. The correspondence of the two experiments and the laboratory choice of a comparison are supplied. Write $c_j(v)=(-1)^{\operatorname{popcount}(j\mathbin{\&}v)}$ for a straight column. Allow all 32 binary columns of the five codes as data processing, including the measured straight, turned and controller columns. The laboratory can evaluate arbitrary columns from its stored code. A single buyer product need not reveal that code. Keep both the code and the pair of endpoint answers private. Release only one scored binary answer at a time. [One extra reported bit](PENDING.md) changes the conclusion.

Choose a nonempty proper subset of the six entries. From every pair across the partition take both endpoints once. At the selected end score $c_3(v)g(v)$, at the other end its negative evaluated there. Average all scores. This is the [normalized contrast](EXPOSURE.md#which-records-give-the-transition-counts) against $c_3g$ for the partition's binary column. For $c_i=c_3$ as the selection this recovers the sharp row $i$. Complementing a selection reverses every score.

Allow pooled lists with convex weights. Keep a preparation if its signed means at straight settings 5 and 6 agree. Every selection already has zero mean at 3. A public observer receives the requested question and its answer only. Selection, entry, clock and pair labels are used by the laboratory to audit the census. A representation on this **restricted** domain need not apply to an observer who receives those labels. In particular the original payees retain their own records.

## What to do on a single marked release

Take the singleton at code 1 and the complement of the singleton at code 6. Pool their equal numbers of endpoints. Repeat with 5 and the complement at 2. Each pair consists of opposite positions of the measured four-cycle. Each arm alone fails the setting 5 versus 6 check. The two pooled tests pass. Write $Z,L,R,M,N$ for straight means 0,1,2,4,7.

| Two selections | Z | L | R | M | N |
|---|---:|---:|---:|---:|---:|
| 1 and complement of 6 | 0 | 3/5 | −3/5 | −3/5 | 3/5 |
| 5 and complement of 2 | 0 | 3/5 | −3/5 | 3/5 | −3/5 |

Indeed a singleton gives weight $1/2$ to its own entry and $-1/10$ to each other before multiplying by $c_3$. Taking half the difference of two singleton lists leaves two weights $\pm3/10$. The signs above follow from the actual straight columns.

## What the comparison forces

Write $z=Z,r=L-R,t=M-N$. Aggregate the signed weights, including $c_3$, by code into $w$. In the order above, with the two 7's combined, the two calibration equations give

$$
 8w=(z-r+t,z+r+t,z-r-t,z+r-t,4z).
$$

This is the [local linear inversion](PREPARATION.md). Every score is $g^\top w$. In particular the whole list is specified by $s=(z,r/\sqrt3,t/\sqrt3)$. Every finite mixture of passing preparations passes.

Assume density matrices, binary effects, ordinary mixing and identical densities for all mixtures with the same public answers. In particular the equal antipodal average is a single $\Omega$. Use its support. The [sharp trine argument](../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter/PROOF.md#the-two-trines) makes $Z,X=(L-R)/\sqrt3,Y=(M-N)/\sqrt3$ reflections commuting with $\Omega$, with $Z$ anticommuting separately with $X,Y$. Here letters denote the corresponding signed observables. The density on the sharp $i$ pole is $\Omega(I+i_{\rm obs})$ with $i_{\rm obs}$ its signed observable. The sharp poles affinely span the three coordinates. Any linear dependence with coefficients summing to zero separates into two equal normalized mixtures. Thus the assignment extends affinely to their span and every passing preparation must have density

$$
 \rho(s)=\Omega(I+zZ+(rX+tY)/\sqrt3).
$$

Identifying only the equal antipodal averages would not justify this step.

For the two rows and their complements positivity gives $\|(2\sqrt3/5)(X\pm Y)\|\le1$. Squaring gives $(24/25)(I\pm C)\le I$, where $C=(XY+YX)/2$. This proves the claim and excludes commuting transverse observables, which would have $\|C\|=1$.

## Why the ambiguity left over is real

Take equal blocks with $Z=\sigma_z$, $X=\sigma_x$ and $Y=c\sigma_x+\sqrt{1-c^2}\sigma_y$ for $c=1/24,-1/24$ respectively. Use $\Omega=I_4/4$ and the displayed density formula. For each binary column write $(a,b,d)=A^\top g$ with $A$ the five-by-three coefficient matrix in the equation for $8w$. Use signed observable $(aZ+\sqrt3 bX+\sqrt3 dY)/8$. The two opposite cross terms cancel in the trace. Thus the predicted score is $g^\top w$.

The [exact check](diagonal.py) verifies the two required positivity tests,

$$
 z^2+(r^2+t^2+2|rt|/24)/3\le1,\qquad
 a^2+3(b^2+d^2+2|bd|/24)\le64.
$$

It checks the second on all 32 columns. For the first, intersect the convex hull of the 62 nonconstant selections with the single equality at settings 5 and 6. It suffices to check selections on that plane and the intersections of segments joining opposite sides. Indeed in mixture weights there are two linear equations including normalization, so any extreme feasible mixture has support at most two. These give 165 distinct points including redundancies. The inequalities hold on all of them. Taking $c=0$ works too. No selection or mixture in this class can tighten the bound.

Run `python3 -IBS exposure.py` and `python3 -IBS diagonal.py` in this directory. The bound is conditional on the stated preparation, observer access and matrix hypotheses. It does not show that arbitrary hidden selections are available as physical preparations, or that the two comparisons implement a coherent operation.
