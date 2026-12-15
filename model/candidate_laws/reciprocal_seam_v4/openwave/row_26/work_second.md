# A shift by two sites removes the extra momentum

**One variation of the measured wave action produces the signed score momentum and its pressure current, up to a local boundary correction.** It is the difference between the centred first derivatives at separations one and two. The second term leaves the stationary pressure readings untouched. It separates two moving launches that the first derivative alone could not distinguish.

[First spatial current](work_spatial.md) · [Action](pair_ruler.md) · [Balance stress](pair_pressure.md) · [Exact matrices and wall comparison](test_work_second.py)

## 1 · The wave and the local correction

Use the [spatial current conventions](work_spatial.md). Reflect the path across the two outer faces to a periodic chain of twice the length, with u even at each wall. Write S for a forward shift, (Su)ᵢ = uᵢ₊₁. On zₜ = exp(−iπt/4)uₜ take

    w₁ = (S−S⁻¹)z/2,    w₂ = (S²−S⁻²)z/4.

Both variations are skew on the doubled chain, commute with the wave operator and reflect oddly. They give interval momentum M and face pressure P by

    Mᵢ = √2 Re[conj(zᵢ) wᵢ′ − conj(zᵢ′) wᵢ],
    P_LR = Re[conj(z_R) w_L − conj(z_L) w_R].

Prime means the next visit. For each variation M′−M = P′_left−P′_right. The original interval has boundary forces.

Write Iᵢ = Im[conj(uᵢ₋₁)uᵢ₊₁] and extend I oddly. Continue the active matching across each wall so the outer face counts as active on a wait. On each face L,R define

    C = 0 on active faces,    C = ΔI_R = −ΔI_L on inactive faces,
    H₂ = (I_L−I_R)/2 + P₂ on active faces,    H₂ = (I_L−I_R)/2 otherwise.

Here Δ means next minus current. At a wall use the existing site to compute C. The [two-pair balance](work_spatial.md) gives ΔI = C_left−C_right. Then

    M₂ = I + H₂,left − H₂,right,         P₂′ = C + ΔH₂.

**Momentum.** On the doubled path the matching permutation A commutes with shifts by two. Write w = w₂. Since z′ = (A−i)z/√2 and w′ = (A−i)w/√2, the contribution from A is Re[conj(zᵢ)w_Ai − conj(z_Ai)wᵢ]. This is +P₂ on the active face if it lies to the left and −P₂ if to the right. The remaining term 2 Im[conj(zᵢ)wᵢ] is (Iᵢ₋₁+Iᵢ₊₁)/2. This proves the first identity, including a repeated end value.

**Wall force.** The balance equations now imply that P₂′−C−ΔH₂ is constant across all faces. At the left wall when the end turns, H₂ = −I₀, H₂′ = −I₀′+P₂′ and C = ΔI₀. When the end waits, H₂ = −I₀+P₂, H₂′ = −I₀′ and C = 0. In the latter case put a = conj(u₀)(u₁−u₂), using the reflected value if necessary. Then P₂ = Re(a)/2. The turn on 12 multiplies the difference by −i, so P₂′ = Im(a)/2 and ΔI₀ = −[Re(a)+Im(a)]/2. This gives zero constant in both cases. At the right wall reflection reverses I, interchanges left and right and preserves P₂, H₂ and C.

**Combining the currents.** For w₁ take H₁ = −p_LR on active faces and p_LR+P₁ on the others, where p_LR = |u_L−u_R|²/2. Set H = H₁−H₂. The [first identity](work_spatial.md) and linearity in the variation give for **w₁−w₂**

    M = m + H_left − H_right,         P′ = K + ΔH.

Here m and K are exactly the signed momentum and face pressure of the contact readings. In a region only its two bounding H values affect the momentum sum. Across consecutive visits the pressure correction telescopes. The [checks](test_work_second.py) cover every one-marker input, both visit orders, both walls and lengths 2,3,4,5,6 and 13 by dyadic operator identities.

## 2a · Which readings decide the correction?

Use the same supplied follow-ups on 288–291–290–481–483–480, Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Index from 0. Keep the exterior and equal charges fixed. Count continuing records including waits. A serves 12,34 then B serves 01,23,45.

* On the [stationary arms](work_metric.md), I and C have zero mean. P₂ is unchanged by each visit, while H₂ returns after two. Therefore P₂ has zero mean on every face. M₂ also has zero mean. The pulse pressure still agrees exactly.
* Before A prepare (|1⟩ ± i|3⟩)/√2 in address notation. The first momentum sums to 1 on both. The second sums to ±1/2 as measured by half the simultaneous X,Y product mean at 291,481. The difference gives the observed totals 1/2 and 3/2. Here the outer H values vanish.
* For a wall control, prepare (|0⟩−|2⟩)/√2. On fresh copies compare X at 288 with X at 291 or 290, or Y at 291, immediately or one visit later. The difference of the two XX means divided by four is the left P₂. Half the XY mean is I₀. The readings are P₂ = 1/4, P₂′ = 0 and ΔI₀ = −1/4. They detect the term a zero-force wall would omit. Absolute error below 1/8 per product mean keeps both nonzero signs resolved.

**2b · Scope.** The cancellation holds on the measured one-step solutions. A general solution of the second-order equation need not obey it. On a Fourier mode the difference of the two spatial generators is i sin(k)(1−cos(k)), cubic at long wavelength. Identifying it with a displacement by one unit of proper length would require an additional argument. The [metric work test](work_metric.md) remains a separate constraint.
