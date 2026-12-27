# 21. Why Does Time Feel Like It's Moving?

How long is the present? By the time you have read this sentence, part of what we just called the present has become the past. Augustine, bishop of Hippo in North Africa, ran into the same problem in the eleventh book of his *Confessions*, written about the year 400. His difficulty was putting into words something he used every day.

"What then is time? If no one asks me, I know; if I want to explain it to a questioner, I do not know."

The line gets quoted as a piece of wisdom. Augustine was after an instrument. He works through the possibilities in the chapters on either side of that sentence and discards each one: the past has gone and cannot be laid alongside a ruler, the future has not arrived and cannot either, and the present has no extent, because anything with extent divides into a part that has gone and a part that has not come. He ends the chapter holding a ruler with nothing in front of it.

What he settles on, having run out of things in the world to measure, is that the measuring happens in the mind: the soul stretched across a memory, an attention and an expectation, so that the quantity being compared against a ruler is an impression rather than an interval of anything. He gives it a name, *distentio animi*. Philosophers have discussed the name for sixteen hundred years. It moves the ruler indoors and leaves the question of what is being laid against it exactly where it was.

Sixteen centuries of instrument-building have not improved his position. In 1967 the thirteenth General Conference on Weights and Measures redefined the second as the duration of 9,192,631,770 periods of the radiation from a particular transition in a cesium-133 atom. That is the most carefully specified duration ever defined, and what it specifies is an interval. A cesium clock counts periods and reports a count. Subtract two counts and you have an interval. Every timepiece anybody has built, from a notched candle to the fountain clocks that keep international atomic time to sixteen digits, reports a difference between two events, and none of them has an output for the present moment, because there is no part of the mechanism that could produce one.

Chapter sixteen pulled three objects out of the single word and answered two of them. Order is which committed repair depends on which: a payment links the payer's journal to the receiver's, and a later record names the records it rests on. The wiring gives a hundred and twenty seam pairs that share an observer and three hundred and fifteen that share nothing, and the certified reads of a particular history fix which pairs it actually ordered. Direction is why that relation runs one way, and it came out of the records themselves: a repair writes a fresh record and changes none written before, so records only accumulate, and every clock, being a count of records, runs one way. The third object was left standing. Why does anything seem to be going by, and what sets the rate? Hand somebody the whole web of dependencies with every strand of it pointed, and they are holding a diagram. Something has to make it go.

## An algebra and a state

The thermometer from chapter three answers one question about the room. Chapter nineteen added instruments that can ask several different questions, including ones where asking in a different order changes the outcome. The algebra of an observer is that collection of questions and the mathematical rules for combining them. Its state gives the odds of the answers. We are going to ask whether the odds themselves can tell us something about a clock.

That pair fixed the floor under position and momentum, and put the ceiling on separated agreement at 2√2 and not a thousandth higher. It also decided which part of the world is classical, by collecting the questions that commute with everything into a center and letting the records live there.

Take the pair apart looking for a clock.

The algebra is a list of questions with a rule for composing them. Nothing in a list ticks. The state is an assignment of numbers to that list. An assignment of numbers is a table. There is no parameter anywhere in either object, no reading that changes, nothing that distinguishes one moment from another, because the specification contains no moments. If time were a primitive ingredient of this world, it would have to be posted in from outside the pair by something that owns a clock, and chapter four's inside-only clause rules that out at the top of the argument: there is no outside to post it from.

Chapter ten's sphere makes the same point in hardware. Its homes pay, write debits and credits, and count their own credits on their own hands. The order in which the computer works through them is bookkeeping: it orders the work, it carries no duration, and no home reads an elapsed time off it, since every order of independent work delivers the same books. News crosses the sphere only with payments, one contact per exchange, and each home counts what reaches it on its own hand. Two homes' readings are two counts from two journals, with nothing that makes a reading of one the same moment as a reading of the other. Whatever supplies the rate has to be manufactured out of a list of questions and a table of odds, because nothing else was ever delivered.

## A room left alone

Leave a room alone for long enough and everything in it arrives at one temperature. The coffee, the mug, the table, the air above the table. The description of that room has collapsed to a single number. The collapse discards almost everything that was ever true about it.

Look at what the single number does. Bring any object at all into the room and the number tells you which way heat will move, for that object and for every other one, without anybody consulting how the room got there. Physicists run that argument the other way daily: write down the system, work out which equilibrium it settles into, and the equilibrium follows from the machinery.

Run that argument backward.

Chapter sixteen took a settled arrangement, the kind the repair law leaves where it finds it, and called the odds it assigns the reference. A state of that kind is in equilibrium, and equilibrium is a word with a hole in the middle of it. In equilibrium with respect to what? Being settled means being unchanged by something. A state is a list of odds. No change is named anywhere on the list.

So work out what it would have to be.

A change that qualifies is a reshuffling of the observer's questions among themselves that respects the algebra: questions go to questions, sums to sums, products to products, and the whole thing is reversible. Line those shuffles up, one for every real number, and the family is what chapter eighteen called a flow, driven by the move it repeats, its generator.

Two demands pick out a flow, the only two in the construction.

The first is that the state's odds are unchanged by it. Every question is worth after the shuffle exactly what it was worth before. That is what being settled means, written out.

The second uses the non-commuting part. In a world where every pair of questions could be answered together, the state's weight for asking A and then B would equal its weight for asking B and then A, because there would be nothing to tell the two orders apart. Chapter nineteen's entire subject is that they differ. So the state carries a gap between the two orders, one gap for every pair of questions. The gap is a fixed feature of the state rather than a nuisance to be argued away. The second demand is that swapping the order costs exactly one unit of the shuffle, the same one unit for every pair of questions, with the amount of shuffling measured along a direction at right angles to the flow's own parameter. That last clause is complex analysis, the one step in the whole construction that cannot be done on a table.

For a state that rules nothing out, giving every possible yes some chance of coming up, which the mathematics calls faithful, the two demands pick out exactly one flow. In finite dimensions faithful means that every eigenvalue of the density matrix is positive. The flow's parameter is a bare number, with no seconds in it.

Minoru Tomita, who lost his hearing at the age of two and published very little in a long career, wrote the construction down in 1967 in a manuscript that the people who received it found close to unreadable. Masamichi Takesaki worked out what it said, passed the results to Jacques Dixmier in the summer of that year, and published a usable version in 1970 as a thin volume of Springer lecture notes. The thing is called **modular flow**, after the algebraic machinery it drops out of rather than after anything it does, and its generator, in chapter eighteen's sense of the word, is called the modular Hamiltonian.

In finite dimensions the generator has a one-line recipe. Take the logarithm of the density matrix and put a minus sign in front.

$$K = -\log \rho$$

Here rho is chapter nineteen's density matrix, the array standing for the state the observer holds, and K is the generator of the flow that state determines. Chapter sixteen's logarithm counted questions and so ran in base two. The one in this recipe is the natural logarithm, in which a doubling is worth 0.693 instead of 1. In an eigenbasis of the density matrix it applies the logarithm to each positive eigenvalue; it is not the entrywise logarithm of an arbitrary array.

## One system, two outcomes

That recipe can be run by hand on the smallest system there is.

Take a two-outcome system, the sort Stern and Gerlach put on a glass plate: one question, two answers, nothing in between. Give the two answers energies of zero and E. Put the system into a thermal state at temperature T, which means the odds of finding it in the upper answer, relative to the lower, drop off as the exponential of minus E divided by T. Temperature is written in energy units throughout, the way physicists write it when they want that exponent to come out as a bare number. The exponential drop-off is the shape of every thermal population in physics. It sets the color of a hot poker and the fraction of a gas that is ionized.

Write the state as its array. Take the logarithm, which acts on the two diagonal entries separately. Put a minus sign in front. What comes out has E divided by T in the upper slot, zero in the lower, and a constant added to both, contributed by the requirement that the odds add up to one.

The constant does nothing. A generator shifted by a constant produces the same flow, since the constant piece commutes with the whole algebra and shuffles nothing. Delete it.

What survives is the energy divided by the temperature. The flow the state determines is the system's own evolution in time, measured in a unit the temperature sets.

Put numbers on it, and take a pencil. A state for this system is a slip with two odds written on it. One ratio settles both of them, because the two have to add up to one. Say the lower answer comes up twenty times for every once the upper one does. Write the slip: 20 in 21 and 1 in 21, and there is nothing else about the system left to write down.

The lower slot of the generator holds zero, so the whole generator is whatever stands in the upper slot. That is the logarithm of the ratio between the two odds.

$$K = \log \frac{\text{odds of the lower answer}}{\text{odds of the upper answer}} = \log 20 = 2.996$$

Add it up yourself. Twenty is two times ten, so its logarithm is the sum of theirs: write 0.693 for the two, write 2.303 for the ten, and the twenty comes to 2.996, four thousandths short of 3. The check runs from the other end, since the exponent 3 gives 20.0855, a shade over the twenty on the slip.

The recipe said the surviving entry would be the energy divided by the temperature, so this system's energy is 2.996 times its temperature, and the flow moves the system along at that rate.

The slip fixes the ratio of energy to temperature and nothing more. Double both and the slip comes out the same. A thermometer supplies the scale.

## Whose clock

The flow belongs to the state, so it changes when the state changes.

Two observers holding different states extract different flows, and the flows run against each other at rates nothing requires to be constant. There is no third flow that either of them is failing to match, because a third flow would need a third state and no such state is held by anybody. Chapter seven left the shared present with nobody to hold it, and Hafele and Keating's flying clocks had a reading to report only when they stood next to the bench clocks. The rate goes the same way. It belongs to whoever holds the state, the way a patch's questions belong to the patch. Two observers can agree on a common coordinate or a calibration, the way two ships agree on Greenwich, and the agreement is something they build.

Halve the temperature with the energies held fixed and the generator doubles, while the ratio of the odds is squared. Twenty to one becomes four hundred to one, and log 400 is twice log 20, about 5.99. The same energies in a colder state give a generator twice as large.

Run the recipe on the state that chapter nine's fair repair settles into by itself and the flow does nothing at all. That state gives every arrangement with the same total the same odds, so every log-odds gap is zero and every question stays where it was. A region with nothing left to settle drives no clock. A clock appears once an observer has read something. Condition the settled state on the first thing an observer records and the odds it holds on the arrangements left in play stop being equal. The logarithms of their ratios are the generator, and the flow that state determines turns at those gaps in its own parameter.

Clocks built on events are local in the same way. An observer's event clock ticks when something happens at its own ports, while repairs elsewhere go on without it. Two observers' event clocks can run at the same average rate and disagree in their readings all the same. Count one observer's ticks between every second tick of the other: the average is two, as it should be, and the counts scatter around that average. Equal rates do not make equal readings. Let one clock's ticks trigger a change in the field the other one counts and the spread changes with it, because the law connecting two clocks is a law about the events they count.

"Time is subjective" is usually said loosely. Here it names an object: a one-parameter family of transformations, extracted from one specific state by a construction with no free choices anywhere in it, different for different states, and computable by hand on a two-outcome system in the time it takes to add two logarithms.

## The center does not move

Records live in the center of the algebra: the questions that commute with everything, which is what makes a record readable without disturbance, copyable to a neighbor, and the same on the second reading as on the first. Run the flow on the center and it does nothing at all. Every element of the center is left exactly where it is by every transformation in the family, at every value of the parameter.

The flow was built to close the gap between asking A and then B and asking B and then A. An element of the center has no gap with anything, because it commutes with everything in the algebra. So there is nothing for the flow to fix about it, and it sits untouched. A record changes only when something writes to it, and writing is a repair event, a different operation from the flow. The price of commuting with everything is having no clock of your own.

Chapter nineteen proved the harsher version, which reaches past this flow to every continuous motion a set of records could have had. The only structure-preserving moves a record algebra has are permutations of its finitely many labels, and a continuous family of permutations would have to jump to get anywhere, so it sits where it started. The classical part changes one discrete relabeling at a time, or it holds.

Put those two facts side by side. **You experience time passing because you are not made only of records.** The part of you that has been committed, written down, made copyable and readable and safe from disturbance, is the part with no flow on it. Whatever is going by is going by in the other part, the questions that refuse to be answered alongside each other, which is where the flow lives and where the entire supply of rate comes from. An observer built out of records and nothing else would hold a complete description of a world, would be able to read it, copy it and compare it with a neighbor's, and would sit inside it at no rate at all, the way chapter seven's recipe card lies on a kitchen counter.

## The flow has no arrow

The flow is reversible. Every transformation in the family has its inverse in the family, which is the transformation at minus the same parameter. That was settled before either demand was written down: what qualified as a change at all was a reshuffling of the questions that loses nothing, and a shuffle that loses nothing can be undone.

So the flow cannot be the source of the arrow, and chapter sixteen was right to hold the two questions apart rather than answer them together. What supplies the arrow is what chapter sixteen said supplies it: the records. Every payment writes a fresh line in two journals and changes none written before, every journal keeps each entry for good, and the debit and the credit a payment writes name the contact it crossed, so no superposition of different contacts survives the move.

Put the two together and you have the whole of what an observer undergoes, in two ingredients doing two different jobs. Records only accumulate, and they supply the direction. The flow the state determines is reversible and supplies the rate. Take away the records and an observer holds a parameter with no arrow along it. Take away the flow and it holds a bare count of events with no duration between them. A clock on a wall is both at once: a count of records, and a rate at which the counting proceeds.

An observer that keeps time joins the two on purpose. Passive repair never turns the flow, because a repair nobody acts on is not one of the flow's shuffles. On the repair law the records cannot supply the turning by themselves, and that limit comes first: the records form a collection of questions that all commute, and on such a collection the modular flow does nothing to the records it can see. So the law gives each home a clock hand that turns by one fixed step at every credit the home receives, with a counter for the laps, and a debit turns no hand ([the executable-model paper](https://github.com/FloatingPragma/observer-patch-holography/blob/main/paper/executable_observer_construction.pdf)). Read against a reference state supplied with the hand, whose three weights are 1, 3 and 9 out of 13, the step is one step of that state's modular flow, and its generator is unique up to a constant that moves nothing, as a theorem [checked in Lean](https://github.com/FloatingPragma/observer-patch-holography/blob/main/Lean/Dynamics/StoneConverse.lean) shows. The step can therefore be divided into fractions, and the home's count of credits is the parameter of a flow. The journal orders the steps, the home's own count numbers them, and every original the home writes names its clock reading. A calibrated clock laid against the count would turn it into seconds. The reference state is supplied, and so is the conversion of a tick into seconds. The records exclude several calibrations. On a stated opening of the complete sphere of size 0 they exclude a fixed conversion between the credit clocks of two neighbors, and on stated openings of the complete spheres of sizes 4 and 5 a regular period per three debits for freely coasting stations and straight light. A clock unit calibrated independently of the payments it times is open research.

## The region's own clock

Chapter eighteen read energy as how fast a phase turns on an observer's own count of credits, with no universal time on offer to borrow, and pointed here for the clock a region's own state supplies.

Here it is. The count orders and numbers the steps: it is the observer's tally of its own records, one credit at a time. The region also holds a state, and the state determines a flow whose parameter can be laid against that count. Energy is well defined region by region because every region carries both: a count of its own, and a rate manufactured out of what it holds. Two regions running at different rates differ in the states they hold. That is the whole of the difference.

Energy is the generator of a region's advance along its own clock. The generator of the modular flow is minus the logarithm of the region's state. For a region in thermal equilibrium those are the same operator, counted in units of the region's own temperature and up to a constant that moves nothing, and the second is a recipe for computing the first out of what the region holds, with no constants fitted to measurements. A thermometer turns the units into joules.

A late inhabitant of the sphere of size 202 keeps a clock of exactly this kind: a count of its own credits, which supplies the direction, and a rate made out of the state it holds. Time goes by for it, and for us, from the same two ingredients.

## The ship that light never catches

Take an observer accelerating steadily through empty space, and have it keep the acceleration up.

Chapter seventeen counted the motions that take one sky onto another and found six. Three of them turn the sky rigidly, and three gather the constellations toward the direction of travel and thin them away from behind, leaving every circle on the sky a circle, and those three are the boosts. Steady acceleration is a boost applied continuously: one parameter, running.

Chapter seventeen also drew the light cone. The cone does something to this observer that it does not do to anyone traveling at a constant speed. Light chasing an accelerating ship from far enough behind never catches it. Signals from that part of the world arrive at no point of the trip, however long the trip is allowed to run. There is a boundary behind the observer, and past that boundary sits a region the observer can never ask a question about, at any time.

That boundary fixes the observer's algebra: the questions about everything on this side of it, and no others, because there are no others it could ever put. And the state is the vacuum, the state of a region with nothing in it, which is the same state everywhere in empty space and is therefore the only other thing the calculation needs.

Feed those two objects into the construction and turn the handle. Out comes a one-parameter family of transformations of the region's questions, determined by the pair, with nobody choosing anything. The family is the boost that carries the accelerating observer along, at every value of the parameter, exactly, with the parameter proportional to the time the observer's own wristwatch records.

Joseph Bisognano and Eyvind Wichmann proved it for quantum field theory in two papers in the *Journal of Mathematical Physics*, "On the duality condition for a Hermitian scalar field" in volume 16 in 1975 and "On the duality condition for quantum fields" in volume 17 in 1976. They were not working on a theory of time. The question in front of them was technical, whether the operators available inside a region exhaust the operators that commute with everything outside it. The flow of the region turned out to be a Lorentz transformation. Their theorem stood on a quantum field theory handed to them complete. Chapter twenty-two finds a free field theory as the description that fits what observers read on their own patch of the screen, and finds the same match one level down: the flow of a region's thermal state is the time its own counted clock keeps.

An observer's clock is a physical article. It ages, it can be photographed, and relativity says exactly how much of it elapses along a given path through the world. The flow a state determines is an abstraction pulled out of an algebra by two demands about bookkeeping, with no clock and no motion anywhere among its inputs. In the one case where both can be computed independently and laid side by side, they are the same motion, at every value of the parameter.

## Warm

The flow has one more property. A thermometer can read it.

The state of empty space, restricted to the region the accelerating observer can ask about, sits unchanged under the flow, and the gap between its two orders of asking costs exactly one unit of that flow. Those are the two demands, and every state meets them against its own flow by construction, which makes them unremarkable until you notice what the flow is here. The flow is a physical motion. The observer is riding it. That second demand, the gap costing one unit, is the condition a physicist writes down to say that a system sits in a heat bath, and here it is written against the ship's own motion. The observer is sitting in what any thermometer it carries will report as a warm bath, in a region of space with nothing in it.

Bill Unruh worked out what an instrument would read. Put a small detector on the ship, something with two levels that can absorb a quantum and record that it did, and count how often it fires. A detector at rest in empty space never fires. The same detector, accelerated, fires at the rate it would fire at while sitting in a bath of radiation at a definite temperature, and the acceleration alone fixes which temperature.

He did that calculation in 1976, in a paper called "Notes on black-hole evaporation" in *Physical Review D*. The temperature is proportional to the acceleration. The constant of proportionality is about four parts in ten to the twenty-first of a degree for every meter per second squared.

Which is why nobody has run into this by accident. Warming yourself by a single degree calls for an acceleration around twenty-five billion billion times the strength of gravity at the Earth's surface, sustained. Every acceleration a human body has ever survived leaves the reading far below what any thermometer built resolves.