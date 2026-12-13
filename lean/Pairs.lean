import Input

namespace Separation
set_option maxRecDepth 8192
set_option maxHeartbeats 4000000

-- x and y in hundredths. The result is H multiplied by 100^4 * s^4.
def energy (x y : Int) : Int :=
  let s : Int := 10^90
  let p := params[0]!
  let k := params[1]!
  let g := params[2]!
  let d := params[3]!
  let u := params[4]!
  let v := params[5]!
  let b := params[6]!
  let a := y*s - p*x
  let q := a*(y*s - k*x) - d*s*x*x
  (10000*(s*x*x - b*y*y) + 100*(u*x^3 + v*x*x*y + s*y^3))*s^3 -
    q^2 - (g*x*a)^2

-- Invert the quartic Bernstein evaluation matrix at i/4, clearing 36.
def edge (x y dx dy : Int) : Bool :=
  let a := energy x y
  let b := energy (x+dx) (y+dy)
  let c := energy (x+2*dx) (y+2*dy)
  let d := energy (x+3*dx) (y+3*dy)
  let e := energy (x+4*dx) (y+4*dy)
  [36*a, -39*a+144*b-108*c+48*d-9*e, 26*a-128*b+240*c-128*d+26*e,
   -9*a+48*b-108*c+144*d-39*e, 36*e].all (fun n => decide (0 ≤ n))

def boundary := edge (-4) 0 0 3 && edge 4 0 0 3 && edge (-4) 12 2 0 &&
  edge (-4) 0 1 0 && edge 0 0 1 0 &&
  decide ((0 : Int) < 5 ∧ 5 < 7 ∧ 7 < 12 ∧ 12 < 85 ∧ 85 < 150)

theorem rectangle : boundary = true := by decide +kernel

structure Band where
  family : Nat
  lo : Int
  hi : Int

def brackets (f : Nat) : List (Int × Int) → List Band
  | a :: b :: xs => ⟨f,a.1,b.1⟩ :: brackets f (b :: xs)
  | _ => []

def inner := levels.zipIdx.flatMap fun (xs,f) => brackets f xs
-- Exact remote coordinate 2 * 10^90 * t², increasing outwards.
def outer := bounds.map fun (j,lo,_) =>
  ((2 * Int.ofNat j + 1) * remote[10]!, if lo > 0 then (1 : Int) else -1)
def bands := inner ++ brackets 5 outer

def pairs : List (Band × Nat) → List ((Band × Nat) × (Band × Nat))
  | [] => []
  | a :: rest => rest.map (fun b => (a,b)) ++ pairs rest

-- The binding checks the order Pocket, Outer, Merged, Cap, Far.
def reason (a b : Band) : Nat :=
  if a.family < 5 ∧ b.family = 5 then 3
  else if a.hi < b.lo ∨ b.hi < a.lo then 0
  else if a.hi = b.lo ∨ b.hi = a.lo then 1
  else if a.family = 0 ∧ b.family = 1 ∧ a.hi < 0 ∧ b.hi < 0 then 2
  else 4

def codes := (pairs bands.zipIdx).map fun ((a,_),(b,_)) => reason a b

theorem classification :
    bands.length = 40 ∧ bands.all (fun a => decide (a.lo < a.hi)) = true ∧
    codes.length = 780 ∧ codes.count 0 = 417 ∧ codes.count 1 = 53 ∧
    codes.count 2 = 10 ∧ codes.count 3 = 300 ∧ codes.all (· < 4) = true := by decide +kernel

theorem pairCertificate : boundary = true ∧ codes.all (· < 4) = true :=
  ⟨rectangle, classification.2.2.2.2.2.2.2⟩

end Separation
