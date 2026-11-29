# A material reference through all comparison signs

Cₙ=⟨X,(DOD)ⁿX⟩. |z|²+(49/27648)|1−z|²≤1.

**Scope**: Complete-cycle returns of two enrolled material arms, and a separate damping bound for uncompensated native service with fixed independent like stocks. OW-31 is locally Partial. The official M10 cell is 🚧 on Interval Echo. [Official cell](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L468)

Prepare A, the compact two-colour alternating dimer wave, and C, the wave at relative gap two, on the two arms of an interferometer. Each arm contains actual material with a shared public sign record. Use common, arm-independent like-stock comparisons. Each endpoint in this experiment always reads the first sector. Undo both native turns immediately after each seam. At time n invert each arm's own spatial preparation coherently and read a common success flag. On that flag the difference of the two path counts in X or Y estimates the real or imaginary part of ⟨X,ΦⁿX⟩, where X=|A⟩⟨C| and the inner product is the trace inner product. Every failed flag contributes zero and remains in the denominator. Separate A/A and C/C measurements give the total success probability. An unconditioned path read before the arm-specific return would have zero initial contrast for these orthogonal waves. [Outcome banks](RECEIPT.json) · [Design](DESIGN.md)

The echoed cross-sign sum on one seam is E=(Id+Ad S)/2, an orthogonal projection on operators. Products within each disjoint matching give projections D and O. Since DX=X, ΦⁿX=(DOD)ⁿX on this source at complete cycles. For any Y, ⟨Y,DODY⟩=‖ODY‖² and DOD≤I. Thus the matched return is a nonnegative mixture of λⁿ for 0≤λ≤1. All its alternating finite differences are nonnegative. The quadrature is real and the principal phases of its nonzero modes are zero. This covers all sign histories and all matching retraced operators in ran D. For A/C the first contrast is 35/384. The all-plus history accounts for 1/64 and histories containing a minus account for 29/384. The next contrast is 1169/32768. At one cycle the three X-bank frequencies are 659/6144, 33/2048 and 2693/3072. Replacing each comparison with a definite interchange and a fair public sign gives the same reader the sequence 1,0,0,1,0,0,1. It resolves the associated ±2π/3 poles. [Author replay](headline.py)

## A passive test with no inverse pulses

Independently prepare fresh copies of the launch marginal for both like-stock comparisons at every contact. Keep that stock fixed throughout. Both A and C at each port have marginal diag(5/6,1/12,1/12). The like-minus probability is 7/48, so a double minus occurs with p=49/2304. A positive cross sign always gives zero booking. A negative cross sign with double like minus gives zero booking, and all its other like outcomes give the active turn. At one seam on the whole first-triplet material (including colour words outside the two-mark space), write P± for the SWAP projectors and U=W⊗W, with U commuting with S. The native map is

Φₑ(X)=P₊XP₊ + pP₋XP₋ + (1−p)UP₋XP₋U†.

Put a=p/(1+p). The first two terms equal aX + (P₊−pP₋)X(P₊−pP₋)/(1+p). Thus Φₑ=a Id+(1−a)Ψₑ for a unital trace-preserving completely positive Ψₑ. The Schwarz inequality and trace preservation give ‖ΨₑX‖₂≤‖X‖₂. Expanding the squared norm of the convex combination gives ‖X‖₂²−‖ΦₑX‖₂²≥p‖X−ΦₑX‖₂². Sum over twelve contacts and use Cauchy–Schwarz on the twelve displacements. For every eigenvalue z of the complete uncompensated cycle,

|z|² + (49/27648)|1−z|² ≤ 1.

Only +1 can be an undamped temporal pole on this fixed-stock service. At phase ±2π/3 the maximum radius is 0.997345108, rounded upward. Two independently seeded simulated stations took 65,536 like-stock draws per bank. They recorded (9,221, 9,465) and (9,584, 9,386) negative AA and BB signs. Simultaneous two-sided 99% Hoeffding intervals for the four frequencies give a conservative radius below 0.997773 at that phase when the stocks are independently drawn. The drawing error addresses the simulated calibration only. Native poles with decay, other feedback calendars and higher-time-resolution observations remain possible. Integer-turn aliases at whole cycles remain unresolved.

The earlier central-source material on one, 20 and 320 cells gives a directly timed spectral gap containing both proposed excited hydrogenic bindings. On the two monitored rings the distinct attenuation values above the fragment threshold are too few to give a three-rung series at any winding. A line spectrum for a charge bound to a central source still needs the same standing material coupled to its own calibrated time or energy reader and a successful held spacing. A finite theorem from a measured precursor on that same material could complete the implication. [OpenWave simplest test](https://github.com/openwave-labs/openwave/blob/88bc21747808ac6acca23d35e8f2c2372a4906e5/MODELS.md#L137)

Two seeded simulated stations sample fresh X and Y banks at one and three cycles. Each bank keeps all 65,536 starts including failed returns. Simultaneous 99% Hoeffding bounds cover all 24 readout frequencies. These draws demonstrate the distribution of observer counts and supply no additional evidence about a physical atom.

## Reproduction

material_wave builds the alternating spatial reference. clock propagates its complete cross operator. positive_return isolates the all-plus history. passive_clock derives the fixed-stock coefficient from both wave marginals. The author headline imports Python’s standard library and the included ring.py. The separately packaged retained_source_check.py verifies attachment to the pinned candidate. [Code](headline.py) · [Source inventory](SOURCE_MAP.json) · [Simulation](SIMULATOR.md)
