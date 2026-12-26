import LJCeiling.Data

/-!
# Kernel-computable lower bounds for `Fhat`

Fixed-point complex balls: `⟨x, y, e⟩` stands for a complex number within `e/Q` of
`(x + i y)/Q`, `Q = 2¹²⁸`. All functions use structural recursion so that the kernel
can evaluate them (`decide +kernel`). This file imports only the Lean core, so that the
kernel checks (`Chunk_*.lean`) load no Mathlib.
-/

namespace LJC

def Q : Nat := 2 ^ 128

/-- Number of squarings after the Taylor step. -/
def Lsq : Nat := 26

structure CB where
  x : Int
  y : Int
  e : Nat

def CB.one : CB := ⟨Q, 0, 0⟩

def CB.mul (a b : CB) : CB :=
  ⟨(a.x * b.x - a.y * b.y) / (Q : Int), (a.x * b.y + a.y * b.x) / (Q : Int),
    a.e + b.e + a.e * b.e / Q + 3⟩

/-- Ball around `exp(i m/D)` from `cos φ ≈ 1 − φ²/2`, `sin φ ≈ φ − φ³/6` (needs `m ≤ D`). -/
def base (m D : Nat) : CB :=
  ⟨(2 * (D : Int) ^ 2 * Q - (m : Int) ^ 2 * Q) / (2 * (D : Int) ^ 2),
    (6 * (D : Int) ^ 2 * m * Q - (m : Int) ^ 3 * Q) / (6 * (D : Int) ^ 3),
    2 * ((5 * Q * m ^ 4 + 96 * D ^ 4 - 1) / (96 * D ^ 4)) + 2⟩

def sqIter : Nat → CB → CB
  | 0, z => z
  | n + 1, z => sqIter n (z.mul z)

/-- `[z, z², z⁴, …]` with `n` entries. -/
def table : Nat → CB → List CB
  | 0, _ => []
  | n + 1, z => z :: table n (z.mul z)

/-- Multiply `c` by `z^d` using the table of repeated squares. -/
def mulBits : List CB → CB → Nat → CB
  | [], c, _ => c
  | t :: l, c, d => mulBits l (if d % 2 = 1 then c.mul t else c) (d / 2)

/-- `Σ (Aᵢ (sin_lo) − Q)` along the sorted shells: an integer `S` with
`Σ wᵢ sin(k rᵢ)/rᵢ ≥ S/Q²`. -/
def evalShells (T : List CB) : CB → Nat → List (Nat × Nat × Nat × Nat) → Int
  | _, _, [] => 0
  | c, p, s :: l =>
      let c' := mulBits T c (s.1 - p)
      (s.2.2.2 : Int) * (c'.y - c'.e) - Q + evalShells T c' s.1 l

def tauQ : Rat := (tauN : Rat) / tauD

/-- `Fhat(0) = 1 + Σ wᵢ − τ R³/3` with `R = 5`. -/
def f0 : Rat := 1 + (cert.map fun c => (c.2.1 : Rat) / c.2.2.1).sum - tauQ * 125 / 3

/-- Lower bound of `Fhat` at a rational `k > 0` (and the exact value at `k = 0`). -/
def lowerAt (k : Rat) : Rat :=
  if k ≤ 0 then f0 else
  let w := sqIter Lsq (base k.num.toNat (k.den * 100 * 2 ^ Lsq))
  let T := table 9 w
  let S := evalShells T CB.one 0 cert
  let b := mulBits T CB.one 500
  1 + (S : Rat) / ((Q : Rat) * Q * k) - tauQ * ((b.y + b.e : Int) : Rat) / ((Q : Rat) * (k * k * k))
    + tauQ * 5 * ((b.x - b.e : Int) : Rat) / ((Q : Rat) * (k * k))

/-- Adaptive bisection: on `[a,b]` accept when `la, lb ≥ θ + M (b−a)²/8`. -/
def cover (θ M : Rat) : Nat → Rat → Rat → Rat → Rat → Bool
  | fuel, a, b, la, lb =>
    if θ + M * ((b - a) * (b - a)) / 8 ≤ la ∧ θ + M * ((b - a) * (b - a)) / 8 ≤ lb then true
    else match fuel with
      | 0 => false
      | n + 1 => cover θ M n a ((a + b) / 2) la (lowerAt ((a + b) / 2)) &&
                 cover θ M n ((a + b) / 2) b (lowerAt ((a + b) / 2)) lb

/-- Scale factor `λ` of crystal-dual-rescale and `θ = 1 − 1/λ`. -/
def lamQ : Rat := 100326016176 / 100000000000
def thetaQ : Rat := 1 - 1 / lamQ

/-- Curvature constant used by the bisection (`M ≥ 2 Mfun`, checked in `Checks.lean`). -/
def Mbound : Rat := 21847 / 100

/-- One chunk `[a, b]` of the bisection, checked in a separate file. -/
def chunkOK (a b : Rat) : Bool := cover thetaQ Mbound 40 a b (lowerAt a) (lowerAt b)

end LJC
