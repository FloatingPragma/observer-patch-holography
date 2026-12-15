# Two ordered scores at the A input, read from the ends

**2a · Observer measurement.** On the [same Level 4 guide](boundary_read.md),
288 and 480 can distinguish the initial ordered means of 290 and 481 after
four continuing counts A,B,A,B. They need additional basis settings on
equivalent trials. With just the shared-basis accepted histories they can
recover the sum but can miss opposite changes of 2/9 in the two scores.

This is a finite detector calculation on release `20261203-electric-seams-v1`,
seed 2026120113, manifest SHA-256
`c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`.
Keep the [chart](six_radii.py) 288–291–290–481–483–480 in order 0…5, its
balanced exterior, equal charges and common phase. A serves 12,34 and B
serves 01,23,45. Trials, aligned service windows, comparison of the records,
basis controls and resets at the two ends are supplied. The same prepared
input must be available across settings. No stationarity or reflection is
required.

## The readings

Let the first A run undisturbed. Use the [three-visit end
instrument](boundary_read.md) with shared first basis F. Before the first B
each end sends its own independent uniform tag. Each records y after B. Run
A and before the last B send a uniform blank from F other than the local
tag. After B measure z in H at 288 and K at 480. Record failures and keep
the four letters on joint success, when both y's differ from the respective
tags. The probability is 1/9 on every input and setting. Pool tags and
blank choices. Use **28 settings** from the four mutually unbiased bases.
Four have F=H=K. The other 24 have all three distinct. There is no extra
phase pulse. These settings suffice, with no claim of minimality.

Write the letters as y,s at 288 and t,w at 480, first then last. Brackets
denote equality indicators. At each shared setting average the two numbers

    a = −[y=s] − [y=w] + [t=w] + [t=s],
    L = 17/4 − 8[s=w] − 4[t=w] + a,
    R = 17/4 − 8[s=w] − 4[y=s] − a.

At each distinct setting average L=χ and R=−χ, with χ given below.
**Sum** the conditional averages over settings. These give the individual
means at 290 and 481 respectively. No setting frequency factor is needed.

## 1 · Transport and the missing phase

Write Pᵢⱼ=(I−Sᵢⱼ)/2 for the odd projector of a swap and T=(I+iS)/(1+i).
For bookkeeping let σ be the four interior inputs after A and τ the same
after just T₂₃ at the next B. Let l,c,r be the odd rates on 12,23,34 in τ.
Moving the [ordered scores](exterior_balance.md) through the visits gives

    ⟨q₂ᴬ⟩ = c+2r+d,       ⟨q₃ᴬ⟩ = c+2l−d,
    d = tr τ T₂₃(P₁₂−P₃₄)T₂₃†.

Indeed q₂ᴬ=P₁₂+2T₁₂†P₂₃T₁₂. At σ its second term becomes
2T₃₄P₂₃T₃₄† = 2T₂₃†P₃₄T₂₃ + P₂₃−P₃₄ by expansion. Reflect for q₃ᴬ.
The correction is the expectation at τ of

    (P₁₂+P₁₃−P₃₄−P₂₄)/2 − i[P₂₃,P₁₂−P₃₄].

The shared settings read the pair part via a. In τ the observed letters
y,t are sharp on 1,4 and s,w have visibility 1/4 on 2,3. Thus any outer to
inner match rate v averaged over F gives odd rate 3−8v, including both
cross matches. The s,w match rate u gives c=11−32u. This proves the shared
terms. Their sum over the two scores already gives the [pooled
measurement](exterior_balance.md).

For the commutator let Y and Z project onto the first replies y and t in F.
Let X and W be the [bare inverses](test_boundary_bare.py) for the last replies
s and w respectively. To compute X, write the projector onto Hₛ minus I/4
in F coordinates. Divide its diagonal entries by 1/4 and subtract 1/4 on
each diagonal. Divide the off-diagonal entries by (5+i)/16 on row y, its
conjugate on column y and 3/8 elsewhere. Return to the original coordinates.
Use K and t for W. The coefficient is real,

    χ = −i tr((Y+Z)[X,W])/4.

To see this, hold F,y,t fixed. On each side the first mismatch projects
the old neighbour on the reply ray and leaves a uniform tag among the
other two. The last reply measures the interior colour through the
invertible channel in the [one-end check](test_boundary_bare.py).
Summing X⊗W times the conditional joint letter probabilities over H,K,s,w
therefore recovers the matrix on 2,3 with y,t fixed, including its weight.
Call it M. Summing (Y−I/4)⊗M over F,y,t recovers the 123 marginal of τ.
Summing M⊗(Z−I/4) gives the 234 marginal. The **same** F works because
the unused outside letter is summed out on each side. Contract these two
triple formulas against the commutators above. The identity part drops
out and tr(S(X⊗W))=tr(XW) gives χ.

If H or K equals F one inverse is diagonal in F, so χ vanishes. For H=K
different from F consider the diagonal of XW in F. If y=t, its y entry
is real. Both terms off that diagonal have the same real multiplier and
their sum before scaling is real by orthogonality or equality of the two
terminal rays. If y differs from t, use the remaining diagonal entry
since tr(XW) is real. The two off-diagonal products there are conjugates
before scaling. Indeed their moduli are equal by mutual unbiasedness
and their sum is real by the same orthogonality. Their multipliers are
also conjugates. This proves the reduction to 28 settings.

## Control and precision

Take D=2i[P₂₃,P₁₂] and prepare the two interior inputs by pulling
τ±=(I±D)/81 back through T₂₃ and A. The ends can start independently.
D has eigenvalues 0, ±√3/2 from the difference of the two three-cycles.
Both inputs are positive. Every shared-basis accepted history has the
same probability on the two inputs because D has zero diagonal in each
common product basis. The failure flag also agrees. Yet tr D²=36 and
tracing out 1 kills D. The ordered means are (7/9,11/9) and (11/9,7/9).
The exclusion concerns the retained histories, with failures pooled.

If each accepted histogram is within ε in total variation at each setting,
each recovered mean has error below 158ε. The shared coefficients range
from −31/4 to 21/4. For distinct settings off-diagonal moduli of X,W are
at most 16/(3√26), so |χ|≤2(16/(3√26))²<2.19. The total range bound is
4·13+24·4.38. For two preparations use the sum of their error bounds.
Using unconditioned joint success frequencies instead requires multiplying
by nine and accounting for the known success rate. An uncalibrated
input-dependent acceptance would invalidate this decoder.

[Tests](test_individual_ends.py) propagate the end instruments independently
of the coefficient derivation and compare both recovered operators on all
81 interior columns. These are exact probability predictions checked
numerically. The comparison resolves a local split of the source. A
physical area, a work unit and an implication for the acceleration of a
released observer remain separate premises.
