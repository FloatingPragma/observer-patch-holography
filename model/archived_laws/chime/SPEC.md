# Chime

**A candidate repair and memory law.** At a contact compare two loads, split their total as evenly as possible, and record both sides. At a shared corner keep a quantum meter. Comparing a meter with its neighbour writes a noisy reading and turns the meter by a phase proportional to the squared disagreement. Comparing the rate of that meter with zero uses the same rule. After the comparisons, observers can separate the changes predictable from their records from the fluctuations that remain.

## 1 · What settles

Each triangular home has three enrolled gateways, an icosahedral twelve-port monitor and a load in 0, 1, 2. Each corner carries one shared canonical pair. At level L a full sphere of N = 20 × 4^L homes has 3N/2 seams and N/2 + 2 corners. There is no ambient embedding in the circuit. Each home knows its oriented sides and the identities of the attached corners. The common naming convention and agreement on these attachments are inputs.

1. Initialize each home independently by drawing one of seven equiprobable labels with loads 0,1,1,1,1,1,2. Draw distinct priorities. Admit every contact. Compare each pair once per pass in the order fixed locally by the priorities. Each endpoint writes both loads before and after. A fresh fair bit places a spare unit. Consult the whole connected component by passing two presence flags. Continue until a vacancy and a double no longer coexist. [Protocol, stopping proof and controls](SPHERE.md)
2. Initialize independent minimum-uncertainty meters with variance 1/2 in both coordinates. Add one third of each home's recorded net gain in the last pass to each of its three corner momenta. For an initially minimal preparation the increment is zero.
3. Normalize corner position by dividing it by the square root of the corner's incident triangle count over six. Compare the normalized positions across every seam. Compare each canonical momentum with zero. Compare positions again. Use half strength on each position comparison. Either type measures a scalar F. The amplitude for report y at relative strength f is

   $$
   M_y=(fs/\pi)^{1/4}\exp[-fs(F-y)^2/2-ifhF^2/2].
   $$

   The action unit is one. Use $h=1/3$, $s=h/2^L$ and $(4+L)4^L$ completed rounds. This schedule buys a vanishing error bound even at the lowest frequency. Its dependence on L is a design choice. All outcomes are kept. Each group of comparisons commutes internally. Successive groups use a declared order. This is a physical hypothesis about the memory attached to a contact.
4. Seal the monitored preparation. Observers can read its fluctuations by measuring an early position, applying a marked sign kick and measuring a late position after a counted interval. During this interval only the phase part of the same comparisons runs. The experiment used $2^L$ rounds. Ending a trial with a sharp read is destructive. The experiment with two simultaneous spatial averages terminates before the early probe. Copies in different settings are new meter preparations at the same recorded load boundary.
5. Close each journal by delivering all the signed reports, including the terminal measurements. A corner has one shared reading. The lowest incident address relays it. Neighbours receive opposite signed copies of a seam answer. Deliver immutable packets using previous-version exchange and the first supplying slot. [Reader](delivery.py)

There are three distinct stopping conditions. The load cost reaches its minimum, the monitor completes its specified number of observations, then the journals have no new reports to deliver. A minimum need not have one unit everywhere. There may still be mobile surplus units if the operator starts another pass. The quantum memory at the stop has finite squeezing error. This law supplies neither exact cessation of coherent motion nor autonomous cooling for an unlimited time.

## 2a · What an observer can read

For the main runs every home records its own acknowledged comparison count after each monitored round and across the release interval. A complete exchange requires the neighbouring counts to match. The [count check](ticks.py) uses no pointer amplitude. These are counted events in the supplied round protocol. The field proof uses a scale per count, with no conversion to independent laboratory time. Load appointments, comparison counts, flood versions and spin-clock ticks have separate origins.

The [field proof](FIELD.md) gives the probability law of the next readings and their continuum limit after subtracting conditional means. Any receiver that has the signed reports can compute those means. The subtraction needs the noisy preparation records, their calibration and the local comparison law. It is an offline comparison after delivery. It uses neither the final answer nor a directly readable hidden phase. Changing only the initial gain changes the predicted mean. Setting all gains to zero leaves the conditional covariance unchanged. Thus the load repair by itself does not explain the vacuum. The memory rule does substantive work.

The [twelve-port service](PORTS.md) has a declared five-dimensional monitor. A possible implementation of the phase is to let F control a pulse of angle $-fhF^2/2$ on a matched +1 ray. The monitor factors out and the meter acquires precisely the desired phase. On the zero eigenspace it acquires none. [Calibration](comparisons.py) checks this operator identity at sharp settings. Coherent control by F is an additional coupling assumption. Substituting the noisy public number y for the operator F would apply only a common phase and would fail. The sampler implements the reduced comparison operator directly. A single scalar field is tested. The finite port algebra does not supply twelve propagating gauge fields.

## 2b · Where spacetime enters

The last three signed gateway reports of a home supply the settings of its spin monitor. [Clock and ruler](CLOCK.md) uses answer frequencies, independent pairs of answers and likelihood ratios. [Independent light test](SKY.md) asks about repeated messages with the same identified recipients. [Holographic interpretation](DECODING.md) specifies what would connect a history of the scalar to an interior field and which metrical identification is still missing.

## Inputs that matter for the verdict

The additional canonical memory, squared phase cost and order of comparison implement wave propagation. Their necessity has not been derived from fair load balancing. In the ideal model the meters and their pointer alphabet are continuous. The file encoding uses floating point. A finite encoding of a continuous-model sample does not implement a finite quantum instrument. [Finite meter](FINITE.md) · [Feedback control](RESET.md) · [Reduced message reader and conditional maximum randomness](REDUCED.md)
