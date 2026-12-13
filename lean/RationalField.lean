import Input
import FixedData
import RationalData

namespace WitnessRational
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

def r : Int := 10^90
def rq : Int := 10^220
def rShift : Int := 10^130
def Mq : Int := 12 * 10^1500
def epsDen : Int := 10^120
def delDen : Int := 10^240

-- In direction (1, t), U_r(1, t) = (r_d, t - p) scaled by rq = 10^220.
-- Returns (P_5(U_r(1, t)) * r * rq^5, B_3(U_r(1, t)) * r * rq^3).
def harmonics (t : Int) : Int × Int :=
  let z1 := sqrtDRat
  let z2 := (t * r - params[0]!) * rShift
  let t1 := z1^2
  let t2 := z2^2
  let l := t1 + t2
  let c3 := z1 * (t1 - 3 * t2)
  let s3 := z2 * (3 * t1 - t2)
  let c5 := z1 * (t1^2 - 10 * t1 * t2 + 5 * t2^2)
  let s5 := z2 * (5 * t1^2 - 10 * t1 * t2 + t2^2)
  let pVal := (remote[0]! * z1 + remote[1]! * z2) * l^2 +
              (remote[2]! * c3 + remote[3]! * s3) * l +
              (remote[4]! * c5 + remote[5]! * s5)
  let bVal := (remote[6]! * z1 + remote[7]! * z2) * l +
              (remote[8]! * c3 + remote[9]! * s3)
  (pVal, bVal)

-- Expected (x*g - y*f, f_x + g_y) at (1, t) for homogeneous degree m, scaled by Mq.
def expected (m : Nat) (t : Int) : Int × Int :=
  let p := params[0]!
  let q := ((t * r - p) * (t * r - params[1]!) - params[3]! * r)^2 +
           (params[2]! * (t * r - p))^2
  let (P, B) := harmonics t
  let angular := match m with
    | 1 => 2 * (r - params[6]! * t^2) * (Mq / r)
    | 2 => 3 * (params[4]! + params[5]! * t + r * t^3) * (Mq / r)
    | 3 => -4 * q * (Mq / r^4)
    | _ => 5 * P * (Mq / (delDen * r * rq^5))
  let density := match m with
    | 1 => params[12]! * (Mq / (epsDen * r))
    | 2 => (params[7]! + params[8]! * t) * (Mq / (epsDen * r))
    | 3 => (params[9]! + params[10]! * t + params[11]! * t^2) * (Mq / (epsDen * r))
    | _ => 5 * B * (Mq / (4 * epsDen * delDen * r * rq^3))
  (angular, density)

def check (m : Nat) (t : Int) : Bool :=
  let sub := rationalTerms.filter fun (_, i, j, _) => i + j == m
  let sums := sub.map fun (n, i, j, a) =>
    let val := if n == 0 then -t^(j + 1) else t^j
    let dv := if n == 0 then Int.ofNat i * t^j else Int.ofNat j * t^(j - 1)
    (val * a, dv * a)
  ((sums.map (·.1)).sum, (sums.map (·.2)).sum) == expected m t

theorem coefficients :
    5 * sqrtDRat > rq ∧ 4 * sqrtDRat < rq ∧
    params[3]! * 10^350 > sqrtDRat^2 ∧
    params[3]! * 10^350 - sqrtDRat^2 < rq ∧
    rationalTerms.length = 28 ∧
    (rationalTerms.map fun (n, i, j, _) => (n, i, j)).Nodup ∧
    (rationalTerms.filter fun (_, i, j, _) => i + j == 4).length = 10 ∧
    (rationalTerms.all fun (n, i, j, a) => decide (n < 2 ∧ 1 ≤ i + j ∧ i + j ≤ 4 ∧ a ≠ 0)) = true ∧
    Mq % (delDen * r * rq^5) = 0 ∧ Mq % (4 * epsDen * delDen * r * rq^3) = 0 ∧
    ([1, 2, 3, 4].all fun m => ([0, 1, 2, 3, 4, 5].all (check m))) = true := by
  decide +kernel

-- Remote form and density/gradient error budgets including rational-approximation tau < 13 * 10^-220
-- (all terms multiplied by 10^600).
theorem budgets :
    10 * (12 * 10^360 + 10^120) + (6^5 * 10^480 + 288 * 10^240) +
      13 * (4000 * 10^500 + 2 * 10^380) < (10^520 : Nat) ∧
    5 * (36 * 10^360 + 10^120) + 15 * 13 * 10^380 < (10^520 : Nat) := by
  decide +kernel

end WitnessRational
