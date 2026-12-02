"""Check the scalar budget inequalities in PROOF-d4.md using rational arithmetic."""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import argparse
import json
from hashlib import sha256

HERE = Path(__file__).resolve().parent
u = F(1, 2**53)
G2_SHA256 = "91e2e00a18b1fb42a0e15eb48bc9962dcc5987eb8477fa979af2021d21478b77"


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def gamma(n):
    return n*u/(1-n*u)


def root_up(x):
    return F(isqrt((x.numerator << 120)//x.denominator)+1, 1 << 60)


def check_grids(model_path):
    """Rebuild the boundary audit for the published grids using the producer."""
    import sys
    sys.path.insert(0, str(HERE))
    import verify4 as producer

    certificate = json.loads((HERE / "results4" / "G2-561.json").read_bytes())
    digest, mass, pairs = producer.model(model_path)
    require(digest == certificate["sha256"] == G2_SHA256 and mass == 1, "source mismatch")
    tables = producer.Tables(9, 9)
    lower_bounds, upper_bounds = [], []
    grid_counts = {}
    for pair, record in zip(pairs, certificate["pares"], strict=True):
        for terms, side in zip(pair[1:], record["lados"], strict=True):
            degree, amplitude, error = producer.geometry(terms, tables)
            require(degree == side["D"] and amplitude == F(side["Q"])
                    and error == F(side["erro_q"]), "boundary record mismatch")
            plan = producer.grid_plan(degree, amplitude, 561, 50)
            require({str(U):len(rs) for U,rs in plan.items()} == side["grelhas"], "grid record mismatch")
            for U, frequencies in plan.items():
                grid_counts[U] = grid_counts.get(U, 0) + len(frequencies)
            field, node_error = producer.low_field(terms, 512, tables)
            sampled = F(float(abs(field).max()))
            loss = (F(22,7)*3*degree/(2*512))**2/2
            require(node_error == error and loss < 1, "invalid boundary enclosure")
            lower_bounds.append(sampled-error)
            upper_bounds.append(min(amplitude, (sampled+error)/(1-loss)))
    require(max(lower_bounds) > F("0.47929731") and max(upper_bounds) < F("0.480949"),
            "boundary refinement failed")
    print("All 16 boundaries checked; 0.47929731 < maximum absolute boundary < 0.480949.")
    print("Radial frequencies counted by side and grid size:", sorted(grid_counts.items()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", action="store_true", help="also recompute the 16 grid enclosures with NumPy")
    args = parser.parse_args()
    model_path = HERE / "model" / "G2.json"
    raw = model_path.read_bytes()
    require(sha256(raw).hexdigest() == G2_SHA256, "G2 SHA-256 mismatch")
    model = json.loads(raw)
    require(model["graus"] == [3,5,7,9] and len(model["pares"]) == 8, "unexpected model dimensions")
    term_count = 0
    addition_bounds = []
    for pair in model["pares"]:
        for side in ("alice", "bob"):
            energies = {l:F(0) for l in model["graus"]}
            for term in pair[side]:
                term_count += 1
                x = F(term["valor"])
                require((x*2**60).denominator == 1, "coefficient off the dyadic grid")
                energies[term["l"]] += x*x/(1 if term["m"] == 0 else 2)
            addition_bounds.append(sum(root_up((2*l+1)*v) for l,v in energies.items()))
    require(term_count == 797 and len(addition_bounds) == 16, "wrong boundary dimensions")
    require(max(addition_bounds) < F(3,2), "boundary addition bound must be below 3/2")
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
    print("All", term_count, "model coefficients lie on the 2^-60 grid; all 16 addition bounds are below 3/2.")
    print("Horner, powers, DFT, weights, contractions and pair-product budgets passed.")
    print("Checked all 512 supported odd degrees and DFT depths 1 through 18.")
    if args.grid:
        check_grids(model_path)


if __name__ == "__main__":
    main()
