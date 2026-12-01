"""Check the scalar budget inequalities in PROOF-d4.md using rational arithmetic."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent
u = F(1, 2**53)


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def gamma(n):
    return n*u/(1-n*u)


def root_up(x):
    return F(isqrt((x.numerator << 120)//x.denominator)+1, 1 << 60)


def main():
    model = json.loads((HERE/"model"/"G1.json").read_bytes())
    addition_bounds = []
    for pair in model["pares"]:
        for side in ("alice", "bob"):
            energies = {l:F(0) for l in model["graus"]}
            for term in pair[side]:
                x = F(term["valor"])
                require((x*2**60).denominator == 1, "coefficient off the dyadic grid")
                energies[term["l"]] += x*x/(1 if term["m"] == 0 else 2)
            addition_bounds.append(sum(root_up((2*l+1)*v) for l,v in energies.items()))
    require(max(addition_bounds) < F(912949,10**6), "boundary bound")
    x = F(159,100)
    horner = sum((4*j+6)*u*x**j/factorial(j) for j in range(26))/(1-110*u)
    tail = x**25/factorial(25) + x**26/factorial(26)
    require(horner+tail < 64*u, "Horner bound")
    # (1+x)^k <= 1/(1-k*x) controls the higher-order products.
    power_step = (1+64*u)*(1+8*u)-1
    require(power_step/(1-1025*power_step) < 128*u, "power propagation")
    dot_stage = (1+4*u)*(1+2*gamma(34))*(1+4*u)*(1+8*u)-1
    require(dot_stage < 160*u, "radix-16 stage")
    for depth in range(1,19):
        require(160*depth*u/(1-160*depth*u) < (192*depth+32)*u, "DFT bound")
        weight_error = 2*((1+4*u)*(1+u)**2*(1+gamma(depth))-1)+5*u
        require(weight_error < (2*depth+20)*u, "folded Fejer weight")
    # The latitude contraction acts on a real row. An absolute floor in a
    # coefficient costs at most 2^-61 times the magnitude of the input.
    for n in range(1,1024,2):
        s = root_up(F(2*n+1))
        B = 2*s+1
        for T in (1,18):  # affine in T; the endpoints cover every intermediate T
            E = (192*T+32)*u
            # Use 1.001 for first-DFT input perturbations and latitude quantization.
            az = F(1001,1000)*E+12*u
            lat = B*(5*E+(2*T+100+3*n+16)*u)+F(1001,1000)*(n+1)*F(1,2**61)
            radial = (4*n+32)*u
            charged = (16*s+24)*(E+(4*n+8*T+120)*u)
            require(F(142,100)*(az+lat)+radial < charged, "component aggregation")
        # Two real reductions per product component, then sums in order and degree.
        require(1/(1-gamma(2*n+8)) < 1+F(1,2**35), "energy inflation")
        require(2*gamma(2*n+8) < (8*n+100)*u, "real pair product")
    print("Boundary addition bound (upper rational):", max(addition_bounds))
    print("All 508 model coefficients were also checked on the 2^-60 grid." if
          sum(len(p[s]) for p in model["pares"] for s in ("alice","bob"))==508
          else "All model coefficients were checked on the 2^-60 grid.")
    print("Horner, powers, DFT, weights, contractions and pair-product budgets passed.")
    print("Checked all 512 supported odd degrees and DFT depths 1 through 18.")


if __name__ == "__main__":
    main()
