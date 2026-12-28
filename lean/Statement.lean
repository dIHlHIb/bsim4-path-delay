import Std
import DCData

/-! # The eight first-passage claims for the comparison inclusion

The ordered time axis and the relation describing inclusion solutions are parameters.
Time stamps are measured from the start of the ramp. Delay subtracts five ps.
One ps contains 5 · 2^100 ticks so both the 1/40 ps ramp grid and all archived
binary64 endpoints are integral. -/

namespace Delay

def ticks : Nat := 5 * 2^100

structure Test where
  mixed : Bool
  stages : Nat
  mV : Nat
  deriving DecidableEq, Repr

def tests : List Test :=
  [⟨false,16,10⟩, ⟨false,16,30⟩, ⟨false,32,10⟩, ⟨false,32,30⟩,
   ⟨true,16,10⟩, ⟨true,16,30⟩, ⟨true,32,10⟩, ⟨true,32,30⟩]

def count (k : Test) := 2*k.stages + if k.mixed then 22 else 0

structure Interval where
  lo : Nat
  hi : Nat
  deriving Repr

/-- Nonnegative time, with the least-lower-bound property. -/
structure Axis (T : Type) where
  le : T → T → Prop
  stamp : Nat → T
  shift : T → Nat → T
  move : ∀ {t u n}, le t u → le (shift t n) (shift u n)
  cancel : ∀ {t u n}, le (shift t n) (shift u n) → le t u
  exactShift : ∀ i j, shift (stamp i) j = stamp (i+j)
  refl : ∀ a, le a a
  trans : ∀ {a b c}, le a b → le b c → le a c
  antisymm : ∀ {a b}, le a b → le b a → a = b
  total : ∀ a b, le a b ∨ le b a
  grid : ∀ i j, le (stamp i) (stamp j) ↔ i ≤ j
  infimum : ∀ P : T → Prop, (∃ t, P t) → ∃ t, (∀ r, P r → le t r) ∧
    ∀ b, (∀ r, P r → le b r) → le b t

def dim (k : Test) := k.stages + if k.mixed then 2 else 0

abbrev State (V : Type) (n : Nat) := Fin n → V

/-- The interpretation is the real line with dyadic marks in units of 2^-100.
Continuity is a parameter because the theorem is over an abstract carrier. -/
structure Space (V : Type) where
  mark : Int → V
  le : V → V → Prop
  trans : ∀ {x y z}, le x y → le y z → le x z
  ordered : ∀ i j, le (mark i) (mark j) ↔ i ≤ j
  continuousOn : ∀ n, (State V n → State V n) → V → V → Prop

def Box {V : Type} (s : Space V) {n} (l h : V) (y : State V n) : Prop :=
  ∀ i, s.le l (y i) ∧ s.le (y i) h

/-- Each component is an independent physical voltage shift. The two extrema
mean -W and +W. The domain contains the whole allowed range. -/
structure Model (V T : Type) where
  axis : Axis T
  allowed : Nat → V → Prop
  extreme : Nat → Bool → V
  endpoint : ∀ w side, allowed w (extreme w side)
  -- A local DC start, including internal stack coordinates in mixed cases.
  space : Space V
  current : (k : Test) → (Fin (count k) → V) → State V (dim k) → State V (dim k)
  -- P(t) means that the last output has reached or exceeded 0.5 V at t.
  trace : (k : Test) → (Fin (count k) → V) → State V (dim k) → (T → Prop) → Prop

variable {V T : Type} (m : Model V T)

def Model.dc (k : Test) (x : Fin (count k) → V) (y : State V (dim k)) :=
  Box m.space (m.space.mark low) (m.space.mark high) y ∧
    ∀ i, m.current k x y i = m.space.mark 0

def Model.solution (k : Test) (x : Fin (count k) → V) (P : T → Prop) :=
  ∃ y, m.dc k x y ∧ m.trace k x y P

def admissible (k : Test) (x : Fin (count k) → V) :=
  ∀ i, m.allowed k.mV (x i)

def vector (k : Test) (slow : Bool) (i : Fin (count k)) : V :=
  let plus := if i.val < 2*k.stages then i.val / 2 % 2 == 0 else decide (i.val < 2*k.stages+11)
  m.extreme k.mV (plus != slow)

def First (P : T → Prop) (t : T) : Prop := P t ∧ ∀ r, P r → m.axis.le t r

def inside (b : Interval) (t : T) : Prop :=
  m.axis.le (m.axis.stamp (5*ticks + b.lo)) t ∧
    m.axis.le t (m.axis.stamp (5*ticks + b.hi))

/-- A lower bound on attainable spread by two actual first passages.
The integer inequality avoids division and does not assume extrema exist. -/
def CaseClaim (k : Test) (b : Interval) : Prop :=
  b.lo ≤ b.hi ∧
  (∀ x, admissible m k x → (∃ P, m.solution k x P) ∧
    ∀ P, m.solution k x P → ∃ t, First m P t ∧ inside m b t) ∧
  ∃ Pf Ps tf ts f s, m.solution k (vector m k false) Pf ∧
    m.solution k (vector m k true) Ps ∧ First m Pf tf ∧ First m Ps ts ∧
    m.axis.le tf (m.axis.stamp (5*ticks+f)) ∧ m.axis.le (m.axis.stamp (5*ticks+s)) ts ∧
    f < s ∧ 10000*(b.hi-b.lo) ≤ 29680*(s-f)

def Eight (results : List (Test × Interval)) : Prop :=
  results.map Prod.fst = tests ∧ ∀ z ∈ results, CaseClaim m z.1 z.2

end Delay
