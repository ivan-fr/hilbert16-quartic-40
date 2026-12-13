import Field
import Slope
import Pairs
namespace Fixed
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192
open Witness

-- Express the enlarged ranges in units of 10^-186.
def innerData := levels.zipIdx.flatMap fun (xs,f) =>
  (xs.zip xs.tail).map fun (a,b) => (f,a.1,b.1,b.2)
def expectedIndex := [0,1,2,3,4,5,6,7,8,9,11,12,13,14,15,16,17,18,19,20,21,22,24,25,26,27,28,30,31,33]
def expand (c : Nat × Nat × Int × Int) : Int × Int :=
  let (_,f,h,w) := c
  let k : Int := if f == 4 then 10^168 else 10^96
  ((h-2*w)*k,(h+2*w)*k)
def checkCenter := (centers.zip innerData).all fun (c,(g,l,h,_)) =>
  let (_,f,_,w) := c
  let (a,b) := expand c
  decide (g = f ∧ 10^66 < w ∧ 10*w < 11*10^71 ∧ l*10^168 < a ∧ b < h*10^168)

def fixed := (centers.zip innerData).zipIdx.map fun ((c,(f,_,_,s)),i) =>
  let (l,h) := expand c
  (i+1,f,l,h,s)

def remoteRows := (List.range 10).map fun i =>
  let j := Int.ofNat (i+1)
  let a := remote[10]!^2 * 100
  (31+i,5,-a*(100*j+2)^2,-a*(100*j-2)^2, if i%2 == 0 then (-1:Int) else 1)

def strips := fixed ++ remoteRows
def signs := strips.map fun (_,_,_,_,s) => s

theorem stability :
    centers.length = 30 ∧ innerData.length = 30 ∧ centers.map (·.1) = expectedIndex ∧
    checkCenter = true ∧ strips = published ∧ strips.length = 40 ∧
    signs.count (-1) = 20 ∧ signs.count 1 = 20 := by decide +kernel

def pairs := Separation.pairs (strips.map fun (i,f,a,b,_) =>
  (Separation.Band.mk f a b,i))
def kind (a b : Separation.Band) : Nat :=
  if a.family < 5 ∧ b.family = 5 then 1
  else if a.hi < b.lo ∨ b.hi < a.lo then 0 else 2
def codes := pairs.map fun ((a,_),(b,_)) => kind a b

theorem separation :
    (strips.all fun (_,_,a,b,_) => decide (a < b)) = true ∧
    codes.length = 780 ∧ codes.count 0 = 480 ∧ codes.count 1 = 300 ∧
    3*101*10^18*10^219 < 10^240 ∧ 200 < 10^219 := by decide +kernel

-- Bounds on the energy charts and the size of the perturbation.
theorem charts :
    4*r < 100*params[3]! ∧ 5*r < 100000*remote[10]! ∧ 100000*remote[10]! < 6*r ∧
    2*(12*29*10^2+6*6*10+4)*10^12 < 10^17 ∧
    2*(12*29*101^2+6*6*101+4)*10^8 < 10^17 ∧
    500*5*202 < 10^6 ∧ 44*10^17 < 10^20 ∧
    (10*2*3^5*101^4*10^120+2*19*3^3*101^4)*10^80 < 10^222 ∧
    98*5*8^2*200^2 > 100*100000*10^2 ∧
    1002*6*10000 < 9*100*100000 ∧
    4*510-5*42*3/2 > 1000 ∧ 200^3 < 10^7 ∧ 21*200*10^7 < 10^11 ∧
    (5*2*13+2*(3*6^4+4*6^2)*10^120)*10^80 < 10^240 := by decide +kernel

-- Multiply drift and the two normalized errors by 10^120.
def drift : Nat := 4*10^16
def disp : Nat := 10^6*(2*10^40+10^17*drift)
def logErr : Nat := 10^6*(2*10^48+10^36*drift+2*10^18*10^17)
theorem transfer :
    2*10^8*10^8 < 10^17 ∧ 2*10^8*(10^16+10^27) < 10^36 ∧
    2*10^18 < 10^120 ∧ drift < 10^96 ∧ disp < 10^47 ∧ logErr < 10^60 ∧
    10^76 > 2000*10^72 + logErr := by decide +kernel
end Fixed
