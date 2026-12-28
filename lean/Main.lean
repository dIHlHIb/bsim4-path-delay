import Records
import Composition

namespace Delay

set_option maxRecDepth 10000 in
set_option maxHeartbeats 2000000 in
theorem checked : accepted records = true := by decide +kernel

theorem eight_cases {V T : Type} (m : Model V T) (analytic : Analysis m)
    (intervals : ∀ r ∈ records, LocalBounds m r) : Eight m (report records) :=
  checker_sound m records analytic intervals checked

def decimalUp (n d : Nat) := (n+d-1)/d

/-- Lower and upper delay, F upper, S lower, spread lower in 10^-5 ps,
and the upward rounded ratio in units of 10^-4, in test order. -/
def published (r : Record) : List Nat :=
  let a := r.box.result.lo
  let b := r.box.result.hi
  let f := r.fast.result.hi
  let s := r.slow.result.lo
  [a*100000/ticks, decimalUp (b*100000) ticks, decimalUp (f*100000) ticks,
    s*100000/ticks, (s-f)*100000/ticks, decimalUp ((b-a)*10000) (s-f)]

theorem printed_results : records.map published =
    [[7614433,8374802,7883145,8145963,262819,28932],
     [6516890,9312218,7516939,8564287,1047348,26690],
     [15405909,16958140,15956866,16489960,533095,29118],
     [13166719,18867304,15212661,17343690,2131030,26751],
     [7751948,8597546,8034223,8363526,329304,25679],
     [6550941,9629640,7702027,8739331,1037304,29680],
     [15543980,17180479,16070961,16752108,681148,24026],
     [13199107,19185918,15397673,17518662,2120990,28227]] := by decide +kernel

#print axioms printed_results
#print axioms checked
#print axioms eight_cases
end Delay
