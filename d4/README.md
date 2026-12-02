# Verifying the G2 bound in dimension four

The G2 model gives **$`K_G(4)\le 1.519266257190`$**, rounded upwards. The calculation uses 281 odd harmonic degrees through 561, window index $`p=281`$ and $`\eta=561/1000`$. The proof derives the cubature and floating-point error bounds and identifies the conditions checked at the actual sample nodes. [Proof](PROOF-d4.md) · [Certificate](results4/G2-561.json)

## Check the supplied certificate

From this directory, with Python 3.10 or newer, run:

```console
python -I -B check4.py
python -I -B roundoff4.py
```

These two commands need only the Python standard library. The first checks the model hash, total weight, harmonic intervals and their maximum radius. It reconstructs the recorded quotient and constructs a second window using Laurent convolution. Both upper bounds round up to **1.519266257190**. It also checks indices 161, 201 and 241 on the same moment intervals. The second program checks the scalar rounding inequalities, the dyadic model coefficients and the boundary addition bound against $`3/2`$ on all sixteen sides. [Quotient output](results4/quotient.txt) · [Rounding and boundary output](results4/roundoff.txt)

With NumPy available, the following command also reconstructs the per-side grid choices and refines the boundary enclosure using 512 nodes per angle. This was the command used for the supplied rounding and boundary output.

```console
python -I -B roundoff4.py --grid
```

## Regenerate the harmonic intervals

The producer reads [model/G2.json](model/G2.json) as bytes. Its expected SHA-256 is `91e2e00a18b1fb42a0e15eb48bc9962dcc5987eb8477fa979af2021d21478b77`. The reference run used CPython 3.14.3, NumPy 2.5.5 and OpenBLAS 0.3.34.237.2 on 64-bit Windows, with one thread. It took **5,770.81 seconds (1 h 36 min 11 s)**, including 124.14 seconds for the tables. [Original run log](results4/run.txt) · [Producer](verify4.py)

Use a new output filename in an existing directory. In PowerShell:

```powershell
$env:OPENBLAS_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
python -I -B verify4.py --output G2-recomputed.json
python -I -B check4.py G2-recomputed.json
```

In a POSIX shell:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B verify4.py --output G2-recomputed.json
python -I -B check4.py G2-recomputed.json
```

The defaults are `--L 561`, `--bits-cubature 50` and the largest window supported by that cutoff, `--m 281`. A quick integration check with a smaller cutoff and a tighter cubature tolerance is:

```console
python -I -B verify4.py --L 81 --m 41 --bits-cubature 58 --output G2-control.json
python -I -B check4.py G2-control.json
```

On the reference backend this short run gives a decimal ceiling of **1.523178705725**. For any other window index $`p`$ the highest required odd degree is $`2p-1`$. Indices above 281 require a new harmonic run with a sufficiently large cutoff. The program supports odd cutoffs up to 1023 and checks the grid and arithmetic limits for the chosen inputs.

## Reading the result

Each `coeff` entry $`[n,a,b]`$ encloses the signed moment $`a/2^{60}\le c_n\le b/2^{60}`$. The `raio_maximo` field gives the largest radius. In `janela`, the integer pairs `t` and `mu` use `window_scale` as their denominator. The odd multipliers are ordered by degree starting at one. `Gamma_sup` and `K_sup` are exact rational upper bounds. `decimal_sup` is the latter rounded upwards. Elapsed times depend on the machine. Different conforming double-precision reductions may also change the final bits of a moment centre. [Arithmetic assumptions](PROOF-d4.md#5-arithmetic-ledger)

The certificate from the full reference run has SHA-256 `b74cfdd52dfb569ac3104e9d8a6b18f951a09f81a4559fd13ddb784876fa2f5a`. The manifest lists the SHA-256 of each distributed file other than the manifest itself. When integrating this directory into its parent collection, the general theorem and its lemmas are in [the parent proof](../PROOF.md#4-the-window-theorem). [File manifest](SHA256SUMS.txt)
