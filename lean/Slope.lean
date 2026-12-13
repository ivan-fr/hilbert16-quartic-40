import FixedData

namespace Remote
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

-- The lower endpoint polynomial is within 4 * 10^-72 on the complex
-- disk of radius 11. Translate y = (j + z/100)/16 using integer Horner.
def tableOK := taylor.zipIdx.all fun ((n,a,b),i) => n == i && b == a+1

def addTimes (u : Int) (n : Int) : List Int → List Int
  | [] => [u]
  | a::as => (u + n*a) :: addTimes a n as

def translate (j : Int) : List Int :=
  (taylor.reverse.foldl (fun (v : Int × List Int) (_,a,_) =>
    (v.1 * 1600, addTimes (a*v.1) (100*j) v.2)) (1,[])).2

def unit : Int := 10^72*1600^52

def check (j : Nat) : Bool :=
  let coeff := translate j
  let s : Int := if j%2 == 0 then 1 else -1
  let mag := (coeff.map Int.natAbs).sum
  let rest := ((coeff.zipIdx.drop 2).map fun (a,i) => a.natAbs*i).sum
  -- Rounded up to 10^-58 including the Cauchy and table errors.
  let err := unit / 10^58
  let slope := 100*(s*coeff[1]! - Int.ofNat rest)-2*err
  let value := Int.ofNat mag + err
  let plus := coeff.sum
  let minus := (coeff.zipIdx.map fun (a,i) => if i%2 == 0 then a else -a).sum
  decide (coeff.length = 53 ∧ slope*10^44 > unit ∧
    ((100*Int.ofNat j-1)*slope-200*value)*10^44 > 200*unit ∧
    (s*plus-err)*10^46 > unit ∧ (-s*minus-err)*10^46 > unit)

theorem tail :
    taylor.length = 53 ∧ tableOK = true ∧
    6*11^53*160*10^60 < 9*160^53*149 ∧ 7^102 > 12*10^83+1 ∧
    15^4*100^5 < 80^4*30^5 ∧ 30*14^4 > 100*10^4 ∧
    14^4*(3000+2660) < 24*10^4*1000 ∧ 10^14+4 < 10^15 := by decide +kernel

theorem tenSlopes : ((List.range 10).map (·+1)).all check = true := by decide +kernel
end Remote
