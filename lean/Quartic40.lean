import Input
import Pairs

def alternating : List (Int × Int) → Bool
  | [] => false
  | [a] => a.2 == 1 || a.2 == -1
  | a :: b :: xs => decide (a.1 < b.1) && a.2 == -b.2 && alternating (b :: xs)

def counts := levels.map fun xs => xs.length - 1

theorem orderedSigns : levels.all alternating = true := by decide
theorem splitCount : counts = [10,12,5,2,1] := by decide
theorem totalCount : counts.sum = 30 := by decide

def small (n : Int) := decide (n.natAbs < 10^90)
theorem coefficientBounds :
    params.length = 13 ∧
    (params.take 4).all small = true ∧
    (params.drop 6).all small = true ∧
    (params[5]!).natAbs < 3*10^90 ∧
    (params[4]!).natAbs < 2*10^90 ∧
    0 < params[2]! ∧ 0 < params[3]! := by decide

-- Coefficient of x^i y^j in div((x,y) x^i y^j).
theorem radialWeight (i j : Nat) : (i+1)+(j+1) = i+j+2 := by omega

-- The table is supplied by the two numerical proofs. Its strict margins
-- and all combinatorial consequences are computed by the kernel here.
def strictRows : Bool :=
  bounds.zipIdx.all fun ((j,l,r),i) =>
    decide (i = j ∧ r = l+1) &&
    (if j%2 = 0 then decide (l > 10^15) else decide (r < -(10^15)))

theorem outerSigns : bounds.length = 11 ∧ strictRows = true ∧
    alternating Separation.outer = true := by decide +kernel

theorem forty : counts.sum + (Separation.outer.length - 1) = 40 := by decide +kernel

def scale : Int := 10^90
def norm (l : List Int) : Int := (l.map Int.natAbs).sum
theorem angularData :
    remote.length = 11 ∧ 0 < remote[10]! ∧ 21 * remote[10]! * 10000 < 18 * scale ∧
    norm (remote.take 6) * 104 < 150 * scale ∧
    norm ((remote.drop 6).take 4) * 102 < 1900 * scale ∧
    remote[6]! ≠ 0 := by decide +kernel

-- q0 = ((p-k)^2 + g^2 - 4d)/(8d) and q1 = (k-p)/(2 sqrt d).
def qCheck : Bool :=
  let p := params[0]!
  let k := params[1]!
  let g := params[2]!
  let d := params[3]!
  let a := (p-k)^2 + g^2 - 4*d*scale
  decide (0 < d ∧ -216*8*d*scale < 1000*a ∧ 1000*a < 216*8*d*scale ∧
    1000^2 * (p-k)^2 < 43^2 * 4*d*scale)

-- D = d0 + d1 cos(2θ) + d2 sin(2θ).
def dCheck : Bool :=
  let p := params[0]!
  let d := params[3]!
  let X := params[9]!
  let Y := params[10]!
  let T := params[11]!
  let v := X*scale^2 + p*Y*scale + p^2*T
  let w := T*d*scale
  decide ((Int.ofNat ((v+w).natAbs + (v-w).natAbs))*2 < d*scale^2 ∧
    100*(Y*scale+2*T*p)^2 < 42^2*d*scale^3 ∧ 102*(25+210) < 300*100)

theorem angularBounds : qCheck = true ∧ dCheck = true := by decide +kernel

-- Rational sides of the strip, contraction and quadrature inequalities.
theorem strip :
    100000 - 21600 - 259*103 > 51000 ∧
    51000 - 45*140 = 44700 ∧
    (447*14^4 > 1000*10^4 ∧
    45^4*1000*100^4 < 16^4*447^5 ∧
    14^4 * (3000+30*14*19/10) < 16*10^4*1000) := by decide +kernel

theorem trapezoidBudget :
    51^100 > 7*50^100 ∧ 7^102 > 8*10^83 + 1 ∧ 102*2*20 < 4096 := by decide +kernel
