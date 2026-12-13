import Input
import FixedData

namespace Witness
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192
def r : Int := 10^90
def M : Int := 12*10^900
def epsDen : Int := 10^120
def delDen : Int := 10^240

-- In direction (1,t), write z=r(t-p), a=r²d. The real harmonics
-- have a common sqrt(d), the imaginary harmonics are rational.
-- Return coefficient pairs scaled by r^6 for P and r^4 for B.
def harmonics (t : Int) : (Int × Int) × (Int × Int) :=
  let z := t*r-params[0]!
  let a := r*params[3]!
  let l := a+z^2
  let c := r*(a-3*z^2)
  let i := z*(3*a-z^2)
  let f := r*(a^2-10*a*z^2+5*z^4)
  let g := z*(5*a^2-10*a*z^2+z^4)
  ((remote[1]!*z*l^2+remote[3]!*i*l+remote[5]!*g,
    remote[0]!*r*l^2+remote[2]!*c*l+remote[4]!*f),
   (remote[7]!*z*l+remote[9]!*i,remote[6]!*r*l+remote[8]!*c))

-- H_k(1,t) and div_k(1,t) normalized to the common integral scale M.
def expected (m : Nat) (t : Int) : (Int × Int) × (Int × Int) :=
  let p := params[0]!
  let q := ((t*r-p)*(t*r-params[1]!)-params[3]!*r)^2+(params[2]!*(t*r-p))^2
  let (P,B) := harmonics t
  let angular := match m with
    | 1 => (2*(r-params[6]!*t^2)*(M/r),0)
    | 2 => (3*(params[4]!+params[5]!*t+r*t^3)*(M/r),0)
    | 3 => (-4*q*(M/r^4),0)
    | _ => (5*P.1*(M/(delDen*r^6)),5*P.2*(M/(delDen*r^6)))
  let density := match m with
    | 1 => (params[12]!*(M/(epsDen*r)),0)
    | 2 => ((params[7]!+params[8]!*t)*(M/(epsDen*r)),0)
    | 3 => ((params[9]!+params[10]!*t+params[11]!*t^2)*(M/(epsDen*r)),0)
    | _ =>
      let mul := 5*(M/(4*epsDen*delDen*r^4))
      (B.1*mul,B.2*mul)
  (angular,density)

-- For the homogeneous degree m part (f,g), check g-t*f and f_x+g_y.
def check (m : Nat) (t : Int) : Bool :=
  let sub := terms.filter fun (_,i,j,_,_) => i+j == m
  let sums := sub.map fun (n,i,j,a,b) =>
    let val := if n == 0 then -t^(j+1) else t^j
    let dv := if n == 0 then Int.ofNat i*t^j else Int.ofNat j*t^(j-1)
    (val*a,val*b,dv*a,dv*b)
  let out := (((sums.map (·.1)).sum,(sums.map (·.2.1)).sum),
              ((sums.map (·.2.2.1)).sum,(sums.map (·.2.2.2)).sum))
  out == expected m t

theorem coefficients :
    triple = [1,0,10^120] ∧ terms.length = 28 ∧
    (terms.map fun (n,i,j,_,_) => (n,i,j)).Nodup ∧
    (terms.all fun (n,i,j,a,b) => decide (n < 2 ∧ 1 ≤ i+j ∧ i+j ≤ 4 ∧ (a ≠ 0 ∨ b ≠ 0))) = true ∧
    M % (delDen*r^6) = 0 ∧ M % (4*epsDen*delDen*r^4) = 0 ∧
    ([1,2,3,4].all fun m => ([0,1,2,3,4,5].all (check m))) = true := by decide +kernel
end Witness
