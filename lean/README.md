# What the delay theorem assumes

[Statement.lean](Statement.lean) states the target in terms of the set of
output traces of a comparison inclusion. A trace is represented by the
predicate that the final output is at least half a volt at a given time.
The time origin is the start of the input ramp. The theorem adds five ps
to every reported delay to compare it to an absolute passage time.

The abstract time axis supplies a total order, greatest lower bounds for
nonempty subsets of nonnegative time, and order-preserving and reflecting
translations by fixed nonnegative durations. One ps contains 5 · 2¹⁰⁰
ticks. This encodes the ramp grid and all exported binary64 times exactly.
It does not restrict trajectories or first passages to the tick grid.

## Checked in Lean

* [DC.lean](DC.lean) assigns each DC equation to the appropriate one
  of seven row types. It verifies all 14 face intervals using signed
  integer ticks of size 2⁻¹⁰⁰. Under the enclosure and continuity
  hypotheses it derives the inward signs and obtains an equilibrium
  by the explicitly assumed Poincaré–Miranda theorem. A solution
  must start at a zero of the current map inside this box.

* [Passage.lean](Passage.lean) adds the ramp and window intervals by
  induction over time readings. The lower walk ends at the guaranteed
  safe prefix. The upper walk ends at a terminal high output. The proof
  combines this with the signed potential bound, including the loss
  allowance on the lower side. It checks that the reported box encloses
  this intersection after subtracting the trigger time.
* A nonempty set of high times has a first point if the below-half set
  is open to the right. Otherwise its greatest lower bound would be
  followed by a larger lower bound. No monotonicity of the output is
  required.
* [Composition.lean](Composition.lean) places F and S in the independent
  offset box, including the extra eleven shifts at each of the last two
  mixed stages. It obtains actual first passages at F and S. An upper
  time f at F and lower time s at S certify an attainable difference
  of at least s−f. The exact test is 10000(U−L) ≤ 29680(s−f), with s > f.
* [Main.lean](Main.lean) kernel-checks the coverage and arithmetic on
  [Records.lean](Records.lean). Each case uses one full-box record and
  two point records. The four fine point runs replace the four corresponding
  coarse ones in the final certificate. The checker sees the raw clocks
  and endpoints before rounding to decimal places for publication.
  `printed_results` checks every displayed certified endpoint, lower
  spread and upward-rounded ratio against the integer tick data.

## Inputs still outside Lean

The theorem is conditional on the interpretation of the ordered axis and
model, and on two explicit families of propositions.

1. `Analysis` requires the external theorem `PoincareMiranda`, continuity
   and valid face enclosures for the DC current map (`DCInputs`),
   existence of an inclusion trace from every such start and right
   openness of the strictly below-half set. The device enclosures,
   differential inclusion existence and continuation and the
   inverse-charge continuity argument are justified outside Lean in
   [PROOF.md](../PROOF.md).
2. `LocalBounds` requires the two clock walks, exclusion of hits before the
   safe prefix, a high terminal output and the inequalities from the signed
   charge potential. These are the outputs needed from the device and
   barrier analysis. The C++ replay checks numerical premises for that
   analysis. No formalization of BSIM4, floating-point interval evaluation,
   the grid, elimination, differential inequalities or the connection from
   those programs to these propositions is included.

No existence claim for the literal discontinuous selection follows from
this theorem. No simulation samples enter the argument.

## Replay

Run `sh check-lean.sh` from the repository root with Lean 4.19.0.
Use `sh check-lean.sh --replay` to build both C++ checkers with clock
logging, replay all 28 files, compare the DC faces and exact exported clocks to the
archived Lean inputs, then check the proofs. This second command has
the same platform and resource requirements as the device checks in
the main README. The generator and the C++ computations are outside
the Lean kernel.
