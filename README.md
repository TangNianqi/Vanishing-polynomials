# Vanishing Polynomial

Compute **vanishing polynomials** over $\mathrm{GF}(2^m)$ using the **fast Walsh–Hadamard transform (FWHT)**:

$$
\Lambda(x)=\prod_{a\in E}(x-a)
$$

This algorithm has a complexity of $O(2^m\log(2^{\tau}))$, where $\tau$ is the smallest integer such that $2^{\tau} \geq |E|$.

The project also provides an implementation of the **Lin–Chung–Han (LCH) novel polynomial basis FFT/IFFT**, which is used as a building block by the algorithm.

---

## Features

- **Table-based finite-field arithmetic**: `GF_ADD`, `GF_MUL`, and `GF_INV` all run in $O(1)$ via the precomputed `pow2vec` / `vec2pow` lookup tables.
- **LCH FFT / IFFT**: transforms polynomials of degree $<2^\mu$ in the $\hat{\mathbb{X}}$ basis in $O(N\log N)$, including the shifted form $F[i]=f(\omega_i+\omega_\beta)$.
- **Extended IFFT**: recovers $2^\mu+1$ coefficients for polynomials of degree $\le 2^\mu$.
- **FWHT-accelerated vanishing polynomial**: splits the point set $E$ into blocks of size $2^\tau$ and multiplies in the logarithm domain using FWHT — overall $O(N\log 2^{\tau})$ with $N=2^m$.
- **Two interchangeable implementations**: `compute_Lambdax_by_FWHT` (v0, reference) and `compute_Lambdax_by_FWHT_v1` (v1, optimized — keeps the per-block arithmetic in the Hadamard domain and needs only one inverse FWHT). Both return identical coefficients.
- **Randomized self-tests** for the FFT/IFFT pair and the vanishing-polynomial routine.

---

## Project Structure

```
.
├── CMakeLists.txt
├── LICENSE
├── README.md
├── include/
│   ├── GF.h               # Lookup-table GF(2^m), global parameters and tables
│   ├── FFT.h              # LCH FFT / IFFT interface
│   └── vanishing_poly.h   # Vanishing-polynomial interface
├── src/
│   ├── GF.c
│   ├── FFT.c
│   └── vanishing_poly.c
└── test/
    ├── test_FFT.c             # FFT / IFFT / extended IFFT self-test
    └── test_vanishing_poly.c  # Vanishing-polynomial self-test
```

---

## Requirements

- A C compiler supporting **C11** (GCC / Clang / MSVC)
- **CMake 3.16** or newer

Verified with `GCC 15.1.0 (MinGW-w64)` and `CMake 4.1.0`.

---

## Building

```bash
cmake -S . -B build
cmake --build build
```

On Windows with MinGW:

```bash
cmake -S . -B build -G "MinGW Makefiles"
cmake --build build
```

Build artifacts:

| Target | Description |
|---|---|
| `libvp.a` | Static library containing the `GF`, `FFT`, and `vanishing_poly` modules |
| `test_FFT` | Self-test for the FFT routines |
| `test_vanishing_poly` | Self-test for the vanishing-polynomial routine |

---

## Running the Tests

```bash
./build/test_FFT              # Windows: .\build\test_FFT.exe
./build/test_vanishing_poly   # Windows: .\build\test_vanishing_poly.exe
```

- `test_FFT` runs 50,000 random rounds each for `FFT→IFFT` and `FFT→extended_IFFT` round-trip checks.
- `test_vanishing_poly` runs 10,000 random point sets and verifies $\Lambda(a)=0$ for every $a\in E$.

Both programs print only a progress percentage on success; on failure they print an error message and wait for the Enter key.

---

## Quick Start

```c
#include "vanishing_poly.h"

int main(void){
    init_GF();      /* must be called before any field operation */
    init_FWHT();    /* must be called before using the vanishing-poly module */

    GFNUM E[GFSIZE] = {1, 2, 3, 7};   /* point set E, all elements distinct */
    int   size      = 4;

    GFNUM Lambdax[GFSIZE + 1] = {0};  /* requires size + 1 elements */
    compute_Lambdax_by_FWHT(Lambdax, E, size);

    print_vec(Lambdax, size + 1);     /* coefficients in the \bar{X} basis */
    return 0;
}
```

> **Note:** the returned coefficients are expressed in the **novel polynomial basis** $\bar{X}$, not in the standard monomial basis. Use `substitution_bar_X(Lambdax, size, beta)` to evaluate the polynomial; do not substitute $x^{\text{index}}$ directly.

> **Faster variant:** `compute_Lambdax_by_FWHT_v1(Lambdax, E, size)` returns exactly the same coefficients with fewer transforms. See [Two Implementations: v0 and v1](#two-implementations-v0-and-v1).

---

## API Overview

### `GF.h` — Finite field

| Function | Description |
|---|---|
| `int init_GF(void)` | Initializes the field tables plus `v`, `omega`, `s_beta`, `para`, and `p_inv`. **Must be called once before anything else.** |
| `GFNUM GF_ADD(GFNUM a, GFNUM b)` | Field addition (XOR) |
| `GFNUM GF_MUL(GFNUM a, GFNUM b)` | Field multiplication (table lookup) |
| `GFNUM GF_INV(GFNUM a)` | Field inversion; `GF_INV(0) == 0` |
| `GFNUM substitution_bar_X(GFNUM *poly, int deg, GFNUM beta)` | Evaluates $f(\beta)$ for a polynomial given in the $\hat{\mathbb{X}}$ basis |
| `void print_vec(GFNUM *v, int n)` | Prints a vector |

Global parameters are defined in `include/GF.h`:

```c
#define m 8             /* GF(2^m) */
#define GFSIZE (1 << m) /* 2^m */
#define primpoly 0435   /* octal: x^8 + x^4 + x^3 + x^2 + 1 */
```

### `FFT.h` — LCH FFT

| Function | Buffer lengths |
|---|---|
| `FFT_bar_X(f, mu, beta, F)` | `f` and `F` each need $2^\mu$ elements |
| `IFFT_bar_X(F, mu, beta, f)` | `F` and `f` each need $2^\mu$ elements |
| `extended_IFFT_bar_X(F, mu, beta, f)` | `F` needs $2^\mu$, `f` needs $2^\mu+1$ elements |

### `vanishing_poly.h` — Vanishing polynomial

| Function | Description |
|---|---|
| `init_FWHT(void)` | Precomputes the $\hat{L}$ and $\hat{L}_\tau$ tables (`hat_L`, `hat_L_tau`); requires `init_GF()` |
| `compute_Lambdajx_by_FWHT(Lambdajx, E_j, size, tau, j)` | Computes a single block $\Lambda_j(x)$ (v0 helper); `Lambdajx` needs $2^\tau+1$ elements |
| `compute_log_eval_Lambdajx_by_FWHT(hat_W, E_j, size, tau, j)` | Returns the Hadamard-domain product $\widehat{T_j}\cdot\widehat{L}_j$ of block $j$ (v1 helper); `hat_W` needs $2^\tau$ elements |
| `compute_Lambdax_by_FWHT(Lambdax, E, size)` | Computes the full $\Lambda(x)$ (v0, reference); coefficients are given in the $\bar{X}$ basis |
| `compute_Lambdax_by_FWHT_v1(Lambdax, E, size)` | Computes the full $\Lambda(x)$ (v1, optimized); same coefficients as v0, about 1.4–2.6× faster |

For `Lambdax`, see the buffer note under [Known Limitations](#known-limitations).

---

## Algorithm Overview

**Subspace polynomials.** Let $v_i=2^i$ be a basis of $\mathrm{GF}(2^m)$ over $\mathrm{GF}(2)$. The subspace polynomials are

$$
s_0(x)=x,\qquad s_i(x)=s_{i-1}(x)\cdot s_{i-1}(x+v_{i-1})
$$

They are cached as `s_beta[i][j] = s_i(\omega_j)`, together with the precomputed conversion factors `para` and `p_inv` between the $\bar{X}$ and $\hat{X}$ bases.

**LCH FFT.**

$$
F[i]=f(\omega_i+\omega_\beta),\qquad \deg f<2^\mu,\quad i=0,\dots,2^\mu-1
$$

The transform merges levels with butterfly operations, giving $O(N\log N)$ complexity.

**Vanishing polynomial via FWHT.**

1. Choose $\tau$ such that $2^\tau\ge |E|$ and split $E$ into $2^m/2^\tau$ blocks $E_j$ by the index of $\omega$.
2. For each block, build the indicator vector $T$, compute $\log\Lambda_j(\omega_l)$ in the logarithm domain with FWHT, then exponentiate back to obtain $\Lambda_j(\omega_l)$.
3. Multiply the per-block evaluations pointwise to obtain $\Lambda(x)$ on $2^\tau$ points.
4. Recover the coefficients with the (extended) IFFT.

Overall complexity is $O(N\log 2^{\tau})$ with $N=2^m$.

---

## Two Implementations: v0 and v1

The library ships two interchangeable implementations of $\Lambda(x)=\prod_{a\in E}(x-a)$.

| | `compute_Lambdax_by_FWHT` (v0) | `compute_Lambdax_by_FWHT_v1` (v1) |
|---|---|---|
| Role | reference implementation | optimized implementation |
| Work per block | FWHT, inverse FWHT, `IFFT_bar_X`, `FFT_bar_X` | one FWHT only |
| Combining blocks | pointwise multiplication of the evaluations | summation of the Hadamard-domain products |
| Final step | one (extended) IFFT | one inverse FWHT + one IFFT |
| Output | coefficients in the $\bar{X}$ basis | identical coefficients |

**Why v1 is faster.** The FWHT is linear and the logarithm of a product is the sum of the logarithms. Instead of inverting every block back to the evaluation domain (as v0 does), v1 keeps the per-block quantity in the Hadamard domain:

1. For every block $j$, `compute_log_eval_Lambdajx_by_FWHT` returns the Hadamard-domain product $\widehat{T_j}\cdot\widehat{L}_j$, where $\widehat{L}_j$ is the precomputed transform of $\log(\omega_l+\omega_{j\cdot 2^\tau})$ stored in `hat_L_tau`.
2. The products are accumulated element-wise: $\sum_j \widehat{T_j}\cdot\widehat{L}_j$.
3. A **single** inverse FWHT of the accumulated vector yields $\sum_j\log\Lambda_j(\omega_i)=\log\Lambda(\omega_i)$ on the $2^\tau$ evaluation points.
4. After exponentiating, the positions that are roots of $\Lambda$ (elements of $E$ inside the first block) are set to zero, and one `IFFT_bar_X` recovers the coefficients.

Only one transform per block is required, so v1 replaces the three additional transforms per block of v0 with a single global inverse FWHT.

**Retaining v0.** v0 is intentionally kept: it is the straightforward reference implementation and serves as an independent cross-check. Both functions return exactly the same coefficients — verified on thousands of random point sets, including the full-block edge cases $|E| = 2^\tau$.

Indicative speed-up of v1 over v0 (GCC 15.1.0, `-O2`, 3,000 calls per row):

| $\lvert E\rvert$ | v0 | v1 | speed-up |
|---|---|---|---|
| 64  | 0.023 s | 0.009 s | 2.56× |
| 128 | 0.030 s | 0.017 s | 1.76× |
| 200 | 0.078 s | 0.043 s | 1.81× |
| 255 | 0.082 s | 0.058 s | 1.41× |

---

## Known Limitations

- `init_GF()` **must** be called first; the `vanishing_poly` module additionally requires `init_FWHT()`.
- Both `compute_Lambdax_by_FWHT` and `compute_Lambdax_by_FWHT_v1` require `0 <= size < GFSIZE`. When `size >= GFSIZE` they return immediately (leaving `Lambdax` zeroed) without performing any computation.
- Both implementations write up to $2^\tau$ coefficients internally, and `Lambdax[2^\tau]` is used when `size == 2^\tau`. Allocate `Lambdax` with `GFSIZE + 1` elements (as the tests do), not exactly `size + 1`.
- `extended_IFFT_bar_X` requires `mu <= m-1`.
- Inside `compute_Lambdajx_by_FWHT`, the branch with `size == 2^tau` additionally requires `tau < m`.
- All elements of `E` must be distinct.
- When changing `m`, `primpoly` must be updated as well; a table of primitive polynomials for $m=2\dots16$ is given in the comments of `GF.h`.
- The test programs call `rand()` without `srand()`, so the random sequence is identical on every run (results are reproducible).

---

## License

This project is released under the **BSD 3-Clause License**. See the [LICENSE](LICENSE) file for details.

---

## References

- S.-J. Lin, W.-H. Chung, Y. S. Han, *Novel Polynomial Basis and Its Application to Reed–Solomon Erasure Codes*, FOCS 2014. (origin of the LCH FFT)

- N. Tang, Y. S. Han, C. Chen, *Computing Vanishing Polynomials with Fast Walsh-Hadamard Transforms*, https://arxiv.org/abs/2611.39008.

- F. Didier, “Efficient erasure decoding of Reed-Solomon codes,” CoRR, vol. abs/0901.1886, 2009.