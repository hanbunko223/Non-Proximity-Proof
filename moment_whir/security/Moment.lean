import Std

/- Mathematical layer only. Entries are signed gaps, with multiplicity.
The bridge from commitments and randomized checks to these hypotheses is
a separate cryptographic reduction in SECURITY.md. No database is imported. -/
namespace Moment

theorem square_nonneg (x : Int) : 0 ≤ x*x := by
  rw [← Int.natAbs_mul_self]
  omega

def u : List Int → Int
  | [] => 0
  | a :: t => a + u t

def v : List Int → Int
  | [] => 0
  | a :: t => a*a + v t

def below : List Int → Nat
  | [] => 0
  | a :: t => (if a < 0 then 1 else 0) + below t

theorem rearrange {l r : List Int} (p : l.Perm r) :
    u l = u r ∧ v l = v r ∧ below l = below r := by
  induction p with
  | nil => simp
  | cons _ _ ih => simp only [u,v,below]; omega
  | swap => simp only [u,v,below]; omega
  | trans _ _ ih jh => omega

theorem centered (l : List Int) (a b : Int) :
    0 ≤ a*a*v l - 2*a*b*u l + (l.length : Int)*b*b := by
  induction l with
  | nil => simp [u,v]
  | cons x xs ih =>
    have hs := square_nonneg (a*x-b)
    have he : a*a*v (x::xs) - 2*a*b*u (x::xs) + ((x::xs).length : Int)*b*b =
        (a*a*v xs - 2*a*b*u xs + (xs.length : Int)*b*b) + (a*x-b)*(a*x-b) := by
      simp only [u,v,List.length_cons,Int.natCast_add,Int.natCast_one]
      grind
    rw [he]
    omega

theorem cauchy (l : List Int) : u l * u l ≤ (l.length : Int) * v l := by
  by_cases hn : l.length = 0
  · simp [List.length_eq_zero_iff.mp hn, u, v]
  have hc := centered l l.length (u l)
  have eq : (l.length : Int)*l.length*v l - 2*l.length*u l*u l +
      (l.length : Int)*u l*u l = (l.length : Int) * ((l.length : Int)*v l - u l*u l) := by
    grind
  rw [eq] at hc
  have hpos : (0:Int) < l.length := by omega
  apply Int.le_of_sub_nonneg
  exact Int.nonneg_of_mul_nonneg_right hc hpos

theorem ordinary (l : List Int) (hu : 0 ≤ u l)
    (hslack : ((l.length:Int)-1)*v l ≤ u l * u l) :
    ∀ x ∈ l, 0 ≤ x := by
  intro x hx
  have hp : l.Perm (x :: l.erase x) := (List.perm_cons_erase hx)
  let t := l.erase x
  obtain ⟨a,b,_⟩ := rearrange hp
  have len := hp.length_eq
  change u l = x + u t at a
  change v l = x*x + v t at b
  have hlen : (l.length:Int)-1 = t.length := by
    change l.length = (x::t).length at len
    simp at len
    omega
  rw [hlen] at hslack
  by_cases hn : x < 0
  · have hlt : u l < u t := by omega
    have hs : u l * u l < u t * u t := by
      have hh := Int.mul_pos (show 0 < u t - u l by omega)
                            (show 0 < u t + u l by omega)
      have id : (u t - u l) * (u t + u l) = u t * u t - u l * u l := by grind
      omega
    have hc := cauchy t
    have hs' := square_nonneg x
    have hb := Int.mul_le_mul_of_nonneg_left (show v t ≤ v l by omega)
      (show (0:Int) ≤ t.length by omega)
    omega
  · omega

theorem sum_below (s t : List Int) : below (s ++ t) = below s + below t := by
  induction s with
  | nil => simp [below]
  | cons _ _ ih => simp [below, ih, Nat.add_assoc]

theorem small (s : List Int) : below s ≤ s.length := by
  induction s with
  | nil => simp [below]
  | cons x t ih => simp only [below,List.length_cons]; split <;> omega

theorem none_below (s : List Int) : below s = 0 ↔ ∀ x ∈ s, 0 ≤ x := by
  induction s with
  | nil => simp [below]
  | cons x t ih => simp [below,ih]

structure Group where
  gaps : List Int
  exceptional : Bool

def allowed (g : Group) : Prop :=
  g.exceptional = false →
    0 ≤ u g.gaps ∧ ((g.gaps.length : Int)-1) * v g.gaps ≤ u g.gaps * u g.gaps

def charge (g : Group) : Nat := if g.exceptional then g.gaps.length else 0

theorem budget (gs : List Group) (valid : ∀ g ∈ gs, allowed g) :
    below (gs.flatMap Group.gaps) ≤ (gs.map charge).sum := by
  induction gs with
  | nil => simp [below]
  | cons g t ih =>
    have h := ih (fun a ha => valid a (List.mem_cons_of_mem _ ha))
    have h1 : below g.gaps ≤ charge g := by
      cases b : g.exceptional with
      | false =>
        obtain ⟨hu,hs⟩ := valid g (by simp) b
        rw [(none_below _).mpr (ordinary _ hu hs)]
        omega
      | true => simpa [charge,b] using small g.gaps
    simp only [List.flatMap_cons, sum_below, List.map_cons, List.sum_cons]
    omega

/-- Permutation follows from authenticated distinct answers and an exhaustive
    interval walk. Equality at the cutoff belongs to neither strict count. -/
theorem exact_top_k (gs : List Group) (selected omitted : List Int)
    (coverage : (gs.flatMap Group.gaps).Perm (selected ++ omitted))
    (valid : ∀ g ∈ gs, allowed g)
    (payment : (gs.map charge).sum = below selected)
    (cutoff : ∀ a ∈ selected, a ≤ 0) :
    (∀ z ∈ omitted, 0 ≤ z) ∧ (∀ a ∈ selected, ∀ z ∈ omitted, a ≤ z) := by
  have h := budget gs valid
  rw [(rearrange coverage).2.2, sum_below, payment] at h
  have out := (none_below omitted).mp (by omega)
  exact ⟨out, fun a ha z hz => Int.le_trans (cutoff a ha) (out z hz)⟩

/-- The packed length and shifted-signed first moment have only one lift. -/
theorem pack_injective (m n a b : Int)
    (hm : 0 ≤ m ∧ m ≤ 1023) (hn : 0 ≤ n ∧ n ≤ 1023)
    (ha : -8388608 ≤ a ∧ a < 4294967296)
    (hb : -8388608 ≤ b ∧ b < 4294967296)
    (eq : (17179869184*m+a) % 18446744069414584321 =
          (17179869184*n+b) % 18446744069414584321) :
    m = n ∧ a = b := by
  let p : Int := 18446744069414584321
  let x := 17179869184*m+a
  let y := 17179869184*n+b
  have h : x - y = p * (x / p - y / p) := by
    change x % p = y % p at eq
    rw [Int.mul_sub, Int.mul_ediv_self, Int.mul_ediv_self, eq]
    omega
  have he : x = y := by
    generalize x / p - y / p = z at h
    change x - y = 18446744069414584321 * z at h
    dsimp [x,y] at *
    omega
  dsimp [x,y] at he
  omega

theorem residue_unique (x y : Int)
    (hx : 0 ≤ x ∧ x < 18446744069414584321)
    (hy : 0 ≤ y ∧ y < 18446744069414584321)
    (eq : x % 18446744069414584321 = y % 18446744069414584321) :
    x = y := by omega

theorem bounds :
    1023 * 2575624 < 2^32 ∧
    1023 * 2575624^2 < 2^53 ∧
    (2^32-1)^2 < 18446744069414584321 ∧
    1022 * 1023 * 2575624^2 + 2^48 < 18446744069414584321 := by decide

/-- Ordinary unsigned first moments cannot represent a negative sum in range. -/
theorem first_lift (s a : Int)
    (hs : -4294967296 < s ∧ s < 4294967296) (ha : 0 ≤ a ∧ a < 4294967296)
    (eq : s % 18446744069414584321 = a % 18446744069414584321) :
    s = a ∧ 0 ≤ s := by
  by_cases h : 0 ≤ s
  · have := residue_unique s a (by omega) (by omega) eq
    omega
  · have h' := Int.add_emod_right s 18446744069414584321
    have := residue_unique (s + 18446744069414584321) a
      (by omega) (by omega) (h'.trans eq)
    omega

/-- The field slack identity implies the required integer inequality.
    The upper bounds on the two sides are established independently. -/
theorem slack_lift (s v m d : Int)
    (hd : 0 ≤ d)
    (left : 0 ≤ s*s ∧ s*s < 18446744069414584321)
    (right : 0 ≤ (m-1)*v+d ∧ (m-1)*v+d < 18446744069414584321)
    (eq : (s*s) % 18446744069414584321 = ((m-1)*v+d) % 18446744069414584321) :
    (m-1)*v ≤ s*s := by
  have := residue_unique _ _ left right eq
  omega

/-- At this interface the randomized walk has matched the true counts
    and moments modulo p. The length and moment bounds come from enrollment.
    No nonnegativity of the signed first moment is assumed. -/
def residue_checks (g : Group) : Prop :=
  g.exceptional = false →
    let n := (g.gaps.length : Int)
    let s := u g.gaps
    let z := v g.gaps
    n ≤ 1023 ∧ -4294967296 < s ∧ s < 4294967296 ∧
    0 ≤ z ∧ z ≤ 1023*2575624^2 ∧
    ∃ a d : Int, (0 ≤ a ∧ a < 4294967296) ∧ (0 ≤ d ∧ d < 281474976710656) ∧
      s % 18446744069414584321 = a % 18446744069414584321 ∧
      (a*a) % 18446744069414584321 = ((n-1)*z+d) % 18446744069414584321

theorem checks_imply_allowed (g : Group) (h : residue_checks g) : allowed g := by
  intro he
  obtain ⟨hn,hl,hr,hz,hv,a,d,ha,hd,hs,eq⟩ := h he
  obtain ⟨hsa,hu⟩ := first_lift _ _ ⟨hl,hr⟩ ha hs
  rw [← hsa] at eq
  refine ⟨hu, ?_⟩
  by_cases h0 : g.gaps.length = 0
  · simp [List.length_eq_zero_iff.mp h0, u, v]
  have l : u g.gaps * u g.gaps ≤ 4294967295*4294967295 :=
    Int.mul_self_le_mul_self hu (by omega)
  have b := Int.mul_le_mul_of_nonneg_right
    (show (g.gaps.length : Int) - 1 ≤ 1022 by omega) hz
  have c := Int.mul_nonneg (show (0:Int) ≤ (g.gaps.length:Int)-1 by omega) hz
  refine slack_lift _ _ _ _ hd.1 ⟨square_nonneg _, ?_⟩ ⟨?_, ?_⟩ eq <;> omega

theorem residue_top_k (gs : List Group) (selected omitted : List Int)
    (coverage : (gs.flatMap Group.gaps).Perm (selected ++ omitted))
    (valid : ∀ g ∈ gs, residue_checks g)
    (payment : (gs.map charge).sum = below selected)
    (cutoff : ∀ a ∈ selected, a ≤ 0) :
    (∀ z ∈ omitted, 0 ≤ z) ∧ (∀ a ∈ selected, ∀ z ∈ omitted, a ≤ z) :=
  exact_top_k gs selected omitted coverage
    (fun g hg => checks_imply_allowed g (valid g hg)) payment cutoff

/-- Exactly one mask gives any accepted output, regardless of the projection. -/
theorem one_mask (D B : Int) (hd : -(2^107) < D ∧ D < 2^107)
    (hb : 3 * 2^107 ≤ B ∧ B < 2^248 + 2^107) :
    ∃ R : Int, (2^108 ≤ R ∧ R < 2^248 + 2^108) ∧ R+D = B ∧
      (∀ R' : Int, R'+D = B → R' = R) := by
  refine ⟨B - D, by omega, by omega, ?_⟩
  intro R' h
  omega

def ell : Int := 2^252 + 27742317777372353535851937790883648493

/-- A malicious group opening need not be a small integer. -/
theorem three_carries (D B R k : Int) (hd : -(2^107) < D ∧ D < 2^107)
    (hb : 0 ≤ B ∧ B < 2^249) (hr : 0 ≤ R ∧ R < ell)
    (eq : B = R + D - ell*k) : k = -1 ∨ k = 0 ∨ k = 1 := by
  unfold ell at *
  omega

#print axioms exact_top_k
#print axioms pack_injective
#print axioms residue_unique
#print axioms bounds
#print axioms first_lift
#print axioms slack_lift
#print axioms residue_top_k
#print axioms one_mask
#print axioms three_carries
end Moment
