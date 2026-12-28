import Statement

namespace Delay

structure Clocks where
  ramp : Interval
  windows : List Interval
  potential : Interval
  loss : Nat
  result : Interval

structure Record where
  test : Test
  box : Clocks
  fast : Clocks
  slow : Clocks

def add (a b : Interval) : Interval := ⟨a.lo+b.lo, a.hi+b.hi⟩

def elapsed (cs : List Interval) : Interval := cs.foldl add ⟨0,0⟩

def valid (n : Nat) (c : Clocks) : Bool :=
  let h := elapsed (c.ramp :: c.windows)
  decide (c.windows.length + 1 = n) &&
  (c.ramp :: c.windows).all (fun b => decide (b.lo ≤ b.hi)) &&
  decide (c.potential.lo ≤ c.potential.hi) &&
  decide (c.result.lo ≤ c.result.hi) &&
  decide (5*ticks + c.result.lo ≤ max h.lo (c.potential.lo - c.loss)) &&
  decide (min h.hi c.potential.hi ≤ 5*ticks + c.result.hi)

def check (r : Record) : Bool :=
  let n := r.test.stages
  valid n r.box && valid n r.fast && valid n r.slow &&
    decide (r.fast.result.hi < r.slow.result.lo) &&
    decide (10000 * (r.box.result.hi - r.box.result.lo) ≤
      29680 * (r.slow.result.lo - r.fast.result.hi))

variable {V T : Type} (a : Axis T)

/-- The clock readings at consecutive section boundaries need not be grid times. -/
def Walk : List Interval → T → T → Prop
  | [], t, u => t = u
  | b :: bs, t, u => ∃ v, a.le (a.shift t b.lo) v ∧ a.le v (a.shift t b.hi) ∧ Walk bs v u

theorem elapsed_sound {t u : T} {i : Interval} {bs : List Interval}
    (h : Walk a bs t u) (hl : a.le (a.stamp i.lo) t) (hh : a.le t (a.stamp i.hi)) :
    a.le (a.stamp (bs.foldl add i).lo) u ∧ a.le u (a.stamp (bs.foldl add i).hi) := by
  induction bs generalizing i t with
  | nil =>
    change t = u at h
    subst t
    exact ⟨hl,hh⟩
  | cons b bs ih =>
    obtain ⟨v,l,r,w⟩ := h
    have e := a.move (n := b.lo) hl
    have f := a.move (n := b.hi) hh
    rw [a.exactShift] at e f
    exact ih (i := add i b) w (a.trans e l) (a.trans r f)

/-- The first-passage inputs from the barrier and signed-charge arguments.
The final window may end at the safe prefix or at the terminal section. -/
structure Replay (c : Clocks) (P : T → Prop) : Prop where
  prefix_safe : ∃ p, Walk a (c.ramp :: c.windows) (a.stamp 0) p ∧ ∀ t, P t → a.le p t
  terminal : ∃ q, Walk a (c.ramp :: c.windows) (a.stamp 0) q ∧ P q ∧
    a.le q (a.stamp c.potential.hi)
  potential : ∀ t, P t → a.le (a.stamp c.potential.lo) (a.shift t c.loss)

/-- Right openness of the strictly below-half set, from continuous output. -/
def BelowOpen (P : T → Prop) := ∀ t, ¬ P t →
  ∃ u, ¬ a.le u t ∧ ∀ r, a.le t r → ¬ a.le u r → ¬ P r

variable (m : Model V T)

theorem firstExists {P : T → Prop} (ho : BelowOpen m.axis P) (h : ∃ q, P q) :
    ∃ t, First m P t := by
  obtain ⟨t,hl,glb⟩ := m.axis.infimum P h
  refine ⟨t,?_,hl⟩
  apply Classical.byContradiction
  intro hn
  obtain ⟨u,hu,hb⟩ := ho t hn
  apply hu
  apply glb
  intro r hr
  exact Classical.byContradiction fun he => hb r (hl r hr) he hr

theorem replay_sound {n : Nat} {P : T → Prop} {c : Clocks} (hc : valid n c = true)
    (h : Replay m.axis c P) (ho : BelowOpen m.axis P) :
    ∃ t, First m P t ∧ inside m c.result t := by
  obtain ⟨p,wp,hp⟩ := h.prefix_safe
  obtain ⟨q,wq,hq,hend⟩ := h.terminal
  obtain ⟨t,first⟩ := firstExists m ho ⟨q,hq⟩
  refine ⟨t,first,?_⟩
  let a := m.axis
  let b := elapsed (c.ramp :: c.windows)
  have base := a.refl (a.stamp 0)
  have l : a.le (a.stamp b.lo) t :=
    a.trans (elapsed_sound a (i := ⟨0,0⟩) wp base base).1 (hp _ first.1)
  have u : a.le t (a.stamp b.hi) :=
    a.trans (first.2 q hq) (elapsed_sound a (i := ⟨0,0⟩) wq base base).2
  have l' : a.le (a.stamp (c.potential.lo - c.loss)) t := by
    by_cases he : c.loss ≤ c.potential.lo
    · apply a.cancel (n := c.loss)
      rw [a.exactShift, Nat.sub_add_cancel he]
      exact h.potential _ first.1
    · rw [Nat.sub_eq_zero_of_le (by omega)]
      exact a.trans ((a.grid _ _).mpr (Nat.zero_le _)) l
  have u' := a.trans (first.2 q hq) hend
  simp only [valid, Bool.and_eq_true, decide_eq_true_eq] at hc
  constructor
  · apply a.trans ((a.grid _ _).mpr hc.1.2)
    change a.le (a.stamp (max b.lo (c.potential.lo-c.loss))) t
    by_cases e : b.lo ≤ c.potential.lo - c.loss
    · rwa [Nat.max_eq_right e]
    · rwa [Nat.max_eq_left (by omega)]
  · refine a.trans ?_ ((a.grid _ _).mpr hc.2)
    change a.le t (a.stamp (min b.hi c.potential.hi))
    by_cases e : b.hi ≤ c.potential.hi
    · rwa [Nat.min_eq_left e]
    · rwa [Nat.min_eq_right (by omega)]

end Delay
