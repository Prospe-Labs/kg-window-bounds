# Checking the G1 bound in dimension four

**Result.** The supplied mixture gives $`K_G(4)\le 1.519664167450`$, rounded upwards, with $`L=321`$, $`m'=161`$ and $`\eta=561/1000`$. The outward arithmetic for the harmonic projections assumes the binary64 operations specified in §5 of the proof. [Proof with source line references](PROOF-d4.md) · [Complete certificate](results4/G1-321.json)

## Read or check the supplied result

Use Python 3.10 or newer. From this directory:

~~~console
python -I -B check4.py
python -I -B roundoff4.py
~~~

Both commands use only the Python standard library. The first independently builds the window, applies it to the 161 supplied harmonic intervals, prints both exact rational bounds and checks the producer's recorded quotient. The last line of the reference output reads `Primary and Laurent decimal ceilings: 1.519664167450 1.519664167450`. The second checks the rational inequalities in the error budget and the bound on all 16 boundaries. [Quotient output](results4/quotient.txt) · [Budget output](results4/roundoff.txt)

## Regenerate the harmonic intervals from the sign model

Use Python with NumPy. The run stored here used CPython 3.13.18, NumPy 2.5.3 and Linux x86-64, on one thread; an earlier run of the same program on CPython 3.14.3, NumPy 2.5.5 and Windows x86-64 gave the same window and the same decimal bound, with 156 of the 161 intervals identical and the other five shifted by less than 2e-18. The verifier imports NumPy and the included Python modules. It reads the exact bytes of [G1.json](model/G1.json), whose SHA-256 must be `87a1e6ba5e505f37a865364a43f5b1eb5ee6cc5087ab881af669b74045ec988a`. The input and certificate keep their original field names.

For PowerShell, from the directory containing `verify4.py`:

~~~powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
python -I -B verify4.py --output G1-recomputed.json
python -I -B check4.py G1-recomputed.json
~~~

For a POSIX shell:

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B verify4.py --output G1-recomputed.json
python -I -B check4.py G1-recomputed.json
~~~

Defaults are `--L 321 --m 161 --bits-cubature 50` for this run (the default window is inferred from the cutoff). The stored run took **292.77 s (4 min 53 s)**, including 16.64 s to build the tables. It processed eight pairs sequentially. Timing depends on hardware and BLAS. The new output filename must be unused and its parent directory must exist. To rerun, choose a fresh name. The run log records the UTC start and finish and the process exit code. [Run log](results4/run.txt) · [Verifier](verify4.py)

In the certificate, `coeff` contains triples $`[n,a,b]`$ meaning $`a2^{-60}\le c_n\le b2^{-60}`$; `raio_maximo` is the largest interval radius. In `janela` the endpoints in `t` and `mu` use the denominator `window_scale`. The odd multipliers appear in increasing degree, starting at one. `Gamma_sup` and `K_sup` are fractions; `decimal_sup` is rounded upwards. `pares` contains the boundary bounds, grids and timings. Timings vary by execution; different conforming BLAS reductions can also produce different last bits in the projection centres. To check exact reproduction of the stored harmonic and window fields on a matching backend, run from this directory:

~~~console
python -c "import json,pathlib; read=lambda p:json.loads(pathlib.Path(p).read_bytes()); a=read('G1-recomputed.json'); b=read('results4/G1-321.json'); keys=('sha256','L','bits','bits_cubatura','massa_entrada','massa_usada','coeff','raio_maximo','janela'); ok=all(a[k]==b[k] for k in keys); print('Exact numerical match:',ok); raise SystemExit(0 if ok else 1)"
~~~

## A second enclosure

The 161 intervals of another program, written without sight of this one, are in [second-enclosure.json](results4/second-enclosure.json), with a [description by its author](results4/second-enclosure.md). To compare them with the certificate and evaluate the bound from them (standard library only):

~~~console
python -I -B cross_check4.py
~~~

All 161 pairs of intervals intersect, the second set lies inside the first, and the second set gives $`K_G(4)\le 1.5196641419977`$ with the same window. [Output](results4/cross-check.txt) · [Script](cross_check4.py)

## A different window

For an index $`p=m'`$ the last required odd moment is $`2p-1`$. The delivered intervals support all $`1\le p\le161`$. A larger index needs a new projection through at least $`L=2p-1`$. For example, to test $`p=162`$:

~~~console
python -I -B verify4.py --L 323 --m 162 --bits-cubature 50 --output G1-L323-m162.json
python -I -B check4.py G1-L323-m162.json
~~~

Keep the same single-thread settings. The program recomputes the grid requirements, radial and angular tables, rounding allowances, root, all required multipliers and the debit for the extra degrees. It accepts odd $`1\le L\le1023`$, $`1\le p\le(L+1)/2`$, cubature tolerances of 24–90 bits and feasible power-of-two grids up to $`2^{18}`$ per axis. Time and memory increase with the cutoff. The two-grid sizes and time reported above apply to $`L=321`$; the $`p=162`$ example is a command for a new calculation. A larger window can increase the final bound.

## Package contents

[Fixed-point roots](roots4.py) support both the normalized transforms and the independent Laurent calculation. [Window arithmetic](window4.py) implements the positive kernel. The two supporting lemmas and the general theorem are in the [companion proof, §§3–4](../PROOF.md#3-two-ingredients). The [SHA-256 manifest](../SHA256SUMS) at the root of the repository lists every file except itself.
