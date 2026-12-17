# 22. Why Do All the Clocks Agree?

Put four clocks on a table and look at what each of them is.

The first is the one chapter twenty-one built: a region holds a state, the state determines a flow, and the flow's parameter is the region's own time. It has no dial. It is a family of transformations of the region's questions, labeled by a bare number. The second is a tally. Something happens at the region's edge and a counter goes up by one. The third is a ripple: a wave moving through whatever fills the region, whose phase you can read off with an interference probe. The fourth is light, or whatever plays its part, arriving from somewhere else after a delay that a ruler and a stopwatch would call a distance divided by a speed.

Physics writes one letter for all four. The *t* in the Schrödinger equation, the *t* in the wave equation, the *t* in the light cone and the *t* that thermal physics turns into an inverse temperature are typeset identically. In a theory that starts with a spacetime, the question never comes up, because the coordinate is handed out before the first equation and every mechanism is required to use it.

This world hands out no coordinate. Each of the four clocks has to be built from the one thing there is, a continuing history of repairs, and each could in principle have come out running at its own rate, in its own units, with no conversion between them. They do not. This chapter builds them one at a time out of the same history and shows that, for the observer holding them, they read one parameter, with conversion factors that each construction supplies. Along the way it picks up a field, a wave, a distance, a minus sign and a quantum field theory, because those turn out to be what agreeing clocks are made of.

## Counting every touch

Start with the tally, since it is the easiest to build and the easiest to get wrong.

An observer region sits in the repair traffic. Seams around it are visited one at a time, each visit compares the two sides and commits the repair law's answer, and many visits change nothing at all, because the two sides agree. The obvious clock counts changes: tick whenever a unit actually moves across one of the region's seams. It is a bad clock.

Chapter twenty-one's timekeeping observer did something else. It stepped its flow at every contact that met its region, including the ones that moved nothing across the seam. That looked like bookkeeping. It is the whole difference between a clock and a noise source. Write down how the region's state changes from one tick of the change-only clock to the next and the result has a mode that flips sign at every tick. A transformation with a negative mode has no logarithm a clock can use, which means no continuous family of positive steps runs through it: there is no way to say what half a tick of that clock would be. Count every touch instead, idle visits included, and the tick-to-tick transformation is positive throughout, its logarithm exists, and the clock can be read at any fraction of a tick.

Call the result an **incident clock**: a counter that advances once whenever a repair meets the region, whatever the repair does.

Different parts of a region are touched at different rates. A single port sits on five or six seams. A whole twelve-port carrier is met by thirty-three. So the raw counts of one observer's port and of its whole carrier disagree from the first visit. Divide each by the number of touches it expects per visit to the observer's region, and the disagreement goes away: the normalized counts converge to one parameter, the observer's own, with the probability of missing by more than any given margin falling off as the history gets finer. A port and a carrier read the same time because both sample the same visits. That makes one observer's counts one count. It does not make two observers' counts one count. Between two observers there is no shared schedule to normalize against, and the agreement chapter twenty-one described has to be built from the records they compare.

Chapter twenty-one had the finite version: two clocks with equal average rates whose readings between ticks scatter. The scatter is real. What the normalization does is make it small against the count as the count grows. A clock is a tally large enough that its fluctuations stop mattering, and the incident clock gets there without anybody synchronizing anything.

## A field out of the tally

Now look at what the tally is counting through.

Every seam visit leaves a trace in the occupations of the two ports it touched. Average those occupations over long stretches of the history and the averages fluctuate, slightly, around the settled value. The fluctuations are not independent from port to port. A unit that left one port has gone somewhere nearby, so neighboring averages are correlated, and the pattern of correlations is a field: a number at every place, with a definite rule for how numbers at different places hang together.

The rule is one operator. Call it A. It is built from the seams, it is positive, and it is local in the strict sense, each port talking only to the ports it shares a seam with. On the screen it has the heat-trace dimension of a surface, two, as it should for a surface. Its inverse is the field's correlation between two places, and as the screen is refined, the correlations on the finer screens converge onto a single continuum operator with a definite domain. Nothing was put in by hand. The occupations were always there; the operator is what their long-run statistics turn out to be.

The simulated observers count the same two. Double the contact radius an observer's journal covers on a complete small sphere and the number of records inside grows by a factor of 3.973, close to the four a surface gives and far from the eight a filled volume would.

Then look at the field at two different times. The correlation between the field read at one clock reading and the field read at another decays exponentially in the difference between the readings, at rates set by A, mode by mode. The slow modes forget slowly and the fast ones fast. The clock in that statement is the normalized incident count from the last section. The field's time is the tally's time: the same parameter that counts touches is the parameter in which the field relaxes, with no conversion factor between them other than the normalization fixed above.

That is two clocks agreeing. It is also the first sign of something larger, because A has appeared twice, once as the field's shape in space and once as the field's rate of forgetting in time.

## A wave on the same count

A field that only relaxes is a heat-like thing. It smooths and forgets. Waves keep their phase, and keeping phase needs something the passive repair traffic does not do.

So give the observer a small quantum memory of its own, kept out of the repair traffic, and couple it to the incident clock in the simplest possible way. Each tick, idle touches included, triggers one fixed step of a walk on that memory. Nothing else touches it between ticks. After N ticks the memory has taken exactly N steps.

The walk is built from the same seams as the field, and its amplitude follows a cosine. In the limit of a fine screen the amplitude is the cosine of the clock reading times the square root of A, with one fixed conversion factor set by how many seams the clock's port sits on. The operator that set the field's shape and its forgetting sets the wave's frequencies. The clock that counted touches drives the oscillation. There is no second clock inside the wave; the wave's time is the tally, read through a cosine.

## Distance is the first answer

Two regions, some way apart on the screen. Disturb the first and watch the second through the wave.

For a while nothing arrives. The wave's response at the second region is exactly zero, with no small tail leaking ahead, until the clock reaches a definite value. After that the response switches on. The value at which it switches on is the distance between the two regions, measured with the field's own operator as a ruler: the largest amount a function can change from one region to the other while its slope, as A measures slope, nowhere exceeds one.

The relaxing field gives the same number by a different route. Its leakage from one region to the other over a short clock interval falls off like a Gaussian in that same distance, and the exact rate of the fall-off reads the distance back out. The bound is sharp. Nothing arrives before the distance, and something does arrive as soon as the clock passes it.

The journals of chapter ten show the same thing in their records. Each observer renews its journal from its neighbors' previous versions, so news of any origin reaches it one contact at a time, and chapter ten's theorem says exactly when, on any network whatever: an observer first holds the record of an origin at its own version k precisely when the shortest chain of contacts between them has k links. Its journal at version k is the ball of contact radius k around itself, and the records added at version k form the shell at that radius. The count an observer keeps and the range it reads are one number.

So distance and duration come out of one apparatus in one unit. A distance is how long the clock runs before a disturbance can be answered, and that makes the speed of the answer one, by construction, for every pair of regions and every observer keeping this clock. Chapter seventeen found one invariant speed from the angle-preserving maps of the sky and noted that the number it takes is a choice of units. This is the same speed from the other end. The cone is the first response of the wave, and the speed of light is the exchange rate between the count the tally keeps and the ruler the field supplies. The meter and the second were tied together in 1983 for exactly this reason: two units for one thing.

## Three directions and one minus sign

The screen supplies two directions. The third comes out of what an observer reads on its own patch of the screen, and chapters fifteen and seventeen found it twice, once through the field and once through clocks.

Through the field, the readings on an observer's patch are a free wave in two directions of space and one of time, and two quantities built from them, the square and the fourth power, carry a free wave in three directions of space inside a ball around the observer whose boundary is a sphere. Through clocks, the preparations that observers on a fork of the level-202 records can tell apart form a round ball, and a clock they write from pairs of their own records ticks more slowly away from the center, at 0.800 of the central rate where the sine of the distance is 0.6. Take the ball's slice as a slice at rest, the comparison distance as the distance light covers, and the written clock as the clock at rest, and the readings are exactly the static patch of a de Sitter spacetime around that observer. Every observer stands at the center of its own patch, and a light front sent outward keeps growing while its areal radius stays below a horizon at the patch's edge. Those three identifications are calibrations. The comparison that tests them, a pair of clocks and a light signal at two radii, where the ratio of physical clock rates has to equal the ratio of the written ones and the light time has to equal the difference in comparison distance, is work in progress.

Run the wave in all three directions. Each tick then triggers two fixed pulses, one carrying the screen's frequency and one carrying the radial frequency, and the two pulses act along axes that do not commute. That one fact fixes how the frequencies combine. The joint frequency is the square root of the sum of their squares, the way the hypotenuse of a right triangle combines its sides. Use axes that commute and the frequencies simply add, which is the wrong answer and fails the direct check. The square-root rule is the dispersion law of a wave moving at one speed in three directions, and it has fallen out of the order in which two pulses act on a memory.

Write the wave's action, the quantity whose stationary paths are the wave's motions. The three space directions enter with the coefficients of A and the radial piece, all positive. The clock direction enters with the opposite sign. Given the wave, that sign is no further convention. The wave is second order in the clock and its spatial operator is positive, and an action with that structure assigns the clock direction a minus sign against the three others. The coefficients of that action are a metric, and its signature is minus, plus, plus, plus. That is the signature of the spacetime of special relativity, recovered from a tally, a positive operator and a cosine.

The native metric is measurable rather than smooth: it is defined almost everywhere, with coefficients pinned between two positive bounds, and it carries a crease where the original faces of the screen meet. Laboratory physics asks for smooth spacetimes and it gets one. Pick any finite list of measurements, wave readings, clock comparisons, interventions, detector outputs, and any tolerance however small. One smooth static spacetime with one time and three space directions reproduces every joint probability on that list within that tolerance. No finite set of observations tells the crease apart from a smooth spacetime.

## The region's own clock, on the wall

Now go back to the first clock on the table, the flow from chapter twenty-one.

Take one mode of the wave and give it the energy the clock assigns: two levels, one frequency apart. Put the mode into a state and ask the chapter twenty-one question, which flow that state determines. Then ask when that flow is the same motion as the wave's own evolution, run in clock time.

The answer is a theorem with no slack in it. The state's own flow equals the clock evolution, rescaled by a constant, exactly when the state is thermal for the clock's energy: odds dropping off as the exponential of the energy times that constant. The constant is the inverse temperature. The match has to hold axis by axis, so a state that leans the right amount in the wrong direction fails, and two modes leaning by the same amount at different frequencies would need two different constants and so fail to share one. A region in equilibrium at one temperature has one conversion factor for every mode, and that factor is its inverse temperature, which is what chapter twenty-one said a thermometer reads.

That puts four readings on one parameter: a tally that counts touches, a field relaxing in its count, a wave oscillating in its count, and the flow of the region's own state, with conversion factors fixed by the seams and the temperature. The region's own time is the time on the wall, multiplied by the temperature.

## Quanta

One mode in one memory is a single quantum system. A field has many quanta. Take many independent copies of the thermal mode and add up their fluctuations, scaled the way the central limit theorem scales them.

Two of the summed quantities come out special. Their commutator has expectation value exactly i, the defining relation of a position and momentum pair, and the products of their exponentials converge to the expectation values of a thermal free quantum field. The two-point function at two clock readings has a real part that oscillates as the cosine of the frequency times the difference in readings, and an imaginary part that oscillates as the sine. The imaginary part is the commutator. It is the piece that has no classical counterpart, and it runs in the same clock as everything else on the table.

Put the screen modes and the radial modes in together and the joint thermal state of the three-dimensional wave has a modular flow, in chapter twenty-one's sense, that is time translation of that same wave, rescaled by its temperature. Bisognano and Wichmann took a quantum field and its vacuum as given and proved that a region's modular flow is a motion. Chapter twenty-one used their result about an accelerating observer to show that the region's flow is a physical motion. That result needed a quantum field theory to stand on. The field theory is here, built from the repair history and running on the observer's own count.

It does not stop at free fields. Add an interaction, a quartic term coupling the radial modes and the screen's constant mode, and the interacting thermal state can be prepared from native operations, its flow fixes an ideal clock, and a native incident clock driving the same interacting system runs in step with that flow. The forces and the matter of part six are fields of this kind. The forces are the transport between carriers, and matter is the knots that transport can tie, which chapter twenty-eight unties.

## A tick has no length

Two words in this chapter have been doing different jobs, and they need pulling apart before any seconds arrive.

A **repair tick** is one repair event: a seam is visited, compared and committed. The history is made of these, and they come in an order, because a repair that reads another's result comes after it. A tick has no length. Stretch every tick in the history by the same factor and not one record law changes, since the odds of every letter at every seam depend on which events happened in which order and on nothing else. That is why every clock in this chapter is built from a count. A count is all a tick hands over.

A **modular clock** is the other kind. It is the flow a region's own state determines, chapter twenty-one's construction, and its rate is built in: the logarithms of the odds the state holds. It has no ticks. It is a continuous family of transformations and can be read at any value of its parameter.

Each needs the other. The repair traffic supplies ticks and no phase. Every branch of a repair is a real operation that settles and erases, so passive repair never advances a phase, and a region it has fully settled gives every arrangement the same odds, which stops its flow dead. The state supplies a rate and no ticks. What joins them is an observer: a small quantum memory, stepped once per touch, whose state is thermal for the energy those steps assign. Then the count of touches and the parameter of the state's own flow are one number, up to the inverse temperature. A clock is an observer converting ticks into phase. Where nothing reads anything, no clock runs.

That also says what a rate is. In this chapter's construction the temperature was one number for the whole region. Over a larger stretch of the world it varies from place to place. The flow belongs to the whole settled state, and each place converts it into its own clock readings through its own temperature, which is how fast the state's flow runs against a local clock. Richard Tolman and Paul Ehrenfest showed in 1930 that a gas settled in a gravitational field is warmer at the bottom than at the top, by exactly the factor by which clocks at the bottom run slow. Carlo Rovelli and Matteo Smerlak read their result in 2011 as the statement that temperature is the speed of time. One flow, warmer at the bottom, means fewer local seconds per step of the flow at the bottom. The satellite clocks of the prologue sit higher, where the settled state is colder, and gain forty-five microseconds a day for that reason. Two clocks disagree when their regions hold different states, and they agree after conversion because both read one history.

## Seven clocks on one sphere

Each observer of the simulated world keeps one clock, and the clock is its journal. The count reads zero at the observer's first home record and goes up by one with every version the observer writes. On the level-202 sphere observer 0's first home record is time zero for observer 0 and for nobody else, and its last exact version, 13,952, is a reading on its own clock. Observer B, one of the group 3,728 contacts away, counts from its own home, and its last exact version is 10,238 on B's clock. No clock belongs to the sphere as a whole. The order in which the simulator dispatches its work, the depth of one record's dependencies and the passes a run is reported in are bookkeeping, and none of them measures elapsed time for anybody.

Two observers who want to compare clocks compare records. A record of one origin that observer 0 first holds at its version 9,279 and observer B first holds at its version 7,395 is one event on two clocks. Chapter ten watched the delays between the seven observers come back out of their records with every direct answer hidden, and chapter seventeen drew the order those delays fix. That order is what the seven agree on. It says which records could have read which and fixes no elapsed time, because stretching every interval keeps every order. The scale comes from what they compare with clocks, ranges and light.

The written clock of the fork is the third kind of agreement. It is a rule an observer runs on its own admitted records: pair them, and tick when the first signs disagree or the running tallies meet. A theorem checked in Lean gives its rate relative to the center as the square root of one minus the square of the sine of the distance, the rate at which a static horizon slows a clock at rest, and the simulated rates come out at 0.80016, 0.80177 and 0.80045 where that rule says 0.800. Two observers holding such clocks at different distances from the center disagree by a factor they can both compute, and once they have converted, they agree.

## Seconds

None of the four clocks has seconds in it. The tally counts touches, the wave oscillates in that count, the region's flow runs in that count multiplied by a temperature, and light covers one unit of the field's distance per unit of count. Each conversion between the four is fixed by the seams and the temperature, and it is the same conversion in every construction, because every construction reads the same history. The one conversion left is to the clock in a metrology laboratory, and it is a single number: how many touches of some region make one period of the cesium transition chapter twenty-one opened with. Fix that once, and every other duration in this world is quoted in seconds by arithmetic.

For the simulated world the construction declares the number: one committed record per Planck time. No record could have forced it, since no record fixes the length of a tick. What fixes it is a measured clock at rest laid beside an observer's own count, the way a laboratory keeps cesium beside its other clocks.

Physics wrote one letter for all four clocks and never had to justify it, because its spacetime came with a coordinate and its equations were required to use it. Here the coordinate is an output. For each observer it is the one parameter that a tally, a field, a wave, a light cone and the region's own state turn out to share, and the reason they share it is that all five are readings of the same continuing repair history, taken by an observer who counts everything that touches it. Appendix D shows how to run the construction on a laptop and read one observer's journal.
