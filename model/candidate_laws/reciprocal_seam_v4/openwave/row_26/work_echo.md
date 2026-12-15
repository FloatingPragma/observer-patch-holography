# Can a delayed measurement recover the missing boundary work?

**Yes, for the proposed spectral energy.** One impulse at 288 and later colour reports from a pair recover the work missed by a three-holder measurement at release. The construction conserves its assigned energy exactly even at finite depth. A second, independent check fails to identify this energy with the response to changing the end contact. The two branches give opposite signs for that derivative despite positive measured pressures.

[Terminal probabilities](work_echo.json) · [Replay](work_echo.py) · [Independent checks](test_work_echo.py) · [Instantaneous reading](strain_probe.md) · [Origin of this energy assignment](momentum_work.md#what-energy-would-obey-the-relations)

## 2a · One sender and two receivers

Use 288–291–290–481–483–480, numbered 0 to 5, and the first four with the others held. Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. These are calculated follow-ups. Keep the same charges and exterior. One sweep F is A then B as in the [standing experiment](standing_strain.md), two continuing records including waits. Use one marker of colour 2 among colour 1. The all-1 word is the phase reference, so the common electric phase cancels.

At 288 launch an equal positive superposition of marker and reference. After m=1 through 16 sweeps on fresh copies, ask each receiver for a match to (1+2)/√2 or (1+i2)/√2 in the two-colour basis. The supplied coherent launch and terminal bases are the only phase controls. Each match probability doubled minus one gives respectively the real or imaginary part of the marker amplitude xⱼ at that receiver. No intermediate readings or outcome selection are used.

Use the near pair (290,291) or the remote pair (481,483). For ordered pair (i,j) form aₘ=(1−i)(xᵢ−xⱼ)/2. The weighted sum below predicts the [work contrast](strain_probe.md) for an entirely different launch with a marker shared between 288 and the pair. The comparison uses the common energy zero of the earlier calculation, with no fitted branch shifts.

| Reading | First nonzero sweep | From the impulse | From mode energies |
|---|---:|---:|---:|
| Near, six | 1 | .772985 | .772992 |
| Remote, six | 2 | .134344 | .134336 |
| Near, four | 1 | .790800 | .790800 |

## 1 · A conserved completion with a controlled tail

Write F's eigenvalues as exp(−iθ). The one-marker [reflection calculation](standing_strain.md) gives 0≤θ≤π. For each sine and cosine plane the phases are π/2±ω with cos ω=(1+cos k)/2. The remaining uniform and alternating lines have phases 0 and π/2. Adopt the proposed continuation to this entire spectrum, including the two lines outside the work test,

    E(θ)=Q(θ)−θ−ln(1+sin θ),    Q(θ)=2−2cos θ+2sin θ.

This is one conditional assignment. Its zero and continuation are assumptions. It is nonnegative since E≥2−2cos θ+sin θ−θ, whose derivative changes from positive to negative only once, with endpoint values of the function 0 and 4−π.

Put R=(I−iF)/2. Its norm is at most r=1/√2. On a mode 1+i exp(−iθ) has squared modulus 2(1+sin θ) and argument π/4−θ/2. Expanding its logarithm as ln 2 + log(1−R) gives the polynomial approximation

    P_D(F) = (2−π/2−ln 2)I − 2(1−i)F + 2(1+i) Σⱼ₌₁ᴰ Rʲ/j = Σ hₘ Fᵐ,
    H_D = Herm P_D(F),       Herm X = (X+X†)/2.

Each H_D commutes with the actual sweep. The operator error is at most 2√2 r^(D+1)/[(D+1)(1−r)]. For E′(θ) the error is at most 2rᴰ by summing the derivative tail geometrically and using |1−R|≥1/√2 on each mode.

There is an exact continuity equation at each depth. With P≤ⱼ the projector onto positions through j and Pⱼ the single-site projector, take

    energyⱼ = Herm[Pⱼ P_D(F)],
    currentⱼ = Herm[(P≤ⱼ − F†P≤ⱼF) P_D(F)].

The change of energyⱼ under F equals currentⱼ₋₁−currentⱼ. The exterior currents vanish. One sweep moves at most two places, so the current matrix has support at most 2D+1½ places from the half-integer cut. At depth 16 this can include the entire six-holder guide. This constructs a signed density on the one-marker sector. It does not assert sitewise positivity or an instantaneous detector.

For u=(1+i)(eᵢ−eⱼ)/2, aₘ=u†Fᵐ e₀. The reverse amplitude e₀†Fᵐu equals aₘ because Fᵀ=AFA†, Ae₀=e₀, Au=−iu and uᵀ=i u†. Thus the work contrast 2 Re(e₀†H_D u) is **2 Re Σ hₘ aₘ**. The constant drops out. The table tests this against standing modes using one-way data alone. The delayed difference explains how the remote term can enter without any local sign at launch.

## 2a · An independent contact variation

Would this energy also respond to a change in the exposure of the actual 288–291 contact with a common factor times its pressure? Test F(η)=exp(−iηP)F with P=(I−S₀₁)/2 the odd projector. This varies only the last turn on that pair. Keep the incoming eigenmode v fixed. The derivative of the mean H_D at zero is accessible using only the original turns.

Launch the same marker mode v as in the [pressure measurement](momentum_work.md) coherently against the all-1 word. At each stop read only 288 and 291 as above. Obtain

    dₘ = (v₀−v₁)* (x₁−x₀) = v†(S₀₁−I) Fᵐv,
    derivative = Re Σ hₘ (im/2) dₘ.

Each of the m derivative insertions has identical expectation on the eigenmode. This calculation needs no continuously tuned contact. In the infinite-depth limit it gives E′(θ) p, where the odd rate p was measured independently by terminal colour matches and the integrated pressure is the number of holders times p. The actual sweep phase alone would give p.

| Six holders | p low | p high | Energy derivative low | Energy derivative high |
|---|---:|---:|---:|---:|
| k=π/3 | .155509 | .344491 | .224697 | −.153268 |
| k=2π/3 | .018784 | .147883 | .012426 | −.245679 |

At D=16 the truncation costs at most .00314 per work contrast and .007813 per derivative. Absolute error ε per raw probability adds at most 38.19ε and 79.2ε respectively. Indeed the amplitude difference costs 4√2 ε, and the respective gains are bounded by 8Σ|hₘ| and 4Σm|hₘ| for m≥1. At ε=.00005 both signs resolve at both pitches, assuming the stated preparations and calibrations. The tests also perturb the turn directly and check the derivative.

**2b · Scope.** This supplies a finite reading of an assigned energy and its response to an end turn. It rules out a common pressure conversion for this specific variation. Proper length change, physical support work, the clock generating the proposed energy and the stress required by the [area test](angular_area.md) remain open. No physical rest mass or gravitational coupling follows.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.work_echo"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_work_echo" "$m.test_strain_probe"
~~~
