
# sirraya-graft-ckks

Implementation of **Grafting: Decoupled Scale Factors and Modulus in RNS-CKKS** — Cheon, Kim, Choe, Kim, Noh, Kang, Mono (2024).

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/Python-3.10+-blue.svg)](https://www.python.org/)

## What this is

A from-scratch implementation of the Grafting CKKS homomorphic encryption scheme. Grafting breaks the tight coupling between scale factors and modulus primes in RNS-CKKS, making it possible to use machine-word-sized primes regardless of the desired computational precision.

## What Grafting solves

In standard RNS-CKKS, the scale factor Δ (which controls numerical precision) dictates the size of every modulus prime. If you want 40-bit precision, all your primes must be ~40 bits. On a 64-bit machine, you waste 24 bits per operation and need more primes than necessary.

Grafting introduces **Universal Sprouts** — small, reusable modulus factors that provide the flexibility to rescale by any amount while keeping unit primes at the machine's word size.

```
Standard:  Q = q₀ × q₁ × ... × qₗ     (each qᵢ ≈ Δ)
Grafting:  Q = q₀ × q₁ × ... × qₗ × r  (qᵢ = word-sized, r | r_top)
```

The sprout `r` is a divisor of `r_top = 2^α × r1 × r2` and can be swapped to achieve any desired rescaling ratio.

## Files

```
sirraya-graft-ckks/
├── grafting_ckks_final.py    # Single-file implementation with tests
├── sprouts_demo.py           # Standalone Universal Sprout exploration
├── grafting_algorithms.py    # Algorithms 1, 3 and Definition 3.1 walkthrough
├── README.md
└── LICENSE
```

## What's implemented

| Component | Paper Section | Status |
|-----------|--------------|--------|
| Negacyclic NTT (twist/untwist) | 2.2 | 64/64 correct vs schoolbook |
| CRT reconstruction | 2.3 | Verified |
| RNS polynomial arithmetic | 2.3 | Multi-prime with NTT |
| Universal Sprouts | 3.2 | `r_top = 2^α × r1 × r2` |
| Rational Rescaling `RS_{Q/Q'}` | 3.1 | Definition 3.1 |
| Modulus Selection | Alg 3 | `Q' ≈ Q/Δ` via sprout swap |
| Homomorphic Multiplication | Alg 1 | Tensor → Relin → Graft rescale |
| RLWE Encryption/Decryption | — | `b = -a·s + m + e` |
| Key Generation | 2.3.4 | Secret key, relinearization key |
| Relinearization | — | `(c₀,c₁,c₂) → (c₀+c₂·s², c₁)` |

## Quick start

```bash
# Clone
git clone https://github.com/your-org/sirraya-graft-ckks.git
cd sirraya-graft-ckks

# Run the full scheme
python grafting_ckks_final.py

# Explore sprouts
python sprouts_demo.py
```

## Example output

```
TEST 1: Negacyclic NTT
  NTT vs Schoolbook: 64/64 ✓ CORRECT!

TEST 2: RNS Polynomial
  Addition: ✓
  NTT Multiply: ✓

TEST 3: Universal Sprout
  r_top = 37 bits, 28 sprouts

TEST 4: Grafting CKKS Multiplication
  Q  = 47 bits (3 primes: 2 unit + r1)
  Q' = 35 bits (2 primes: 1 unit + r2)
  Q/Q' = 4450 (target Δ = 4096)

  Coeff    Decrypted      Expected       Error
  0        0.276367       0.300000       2.36e-02
  1        -0.000244      0.000000       2.44e-04
  2        -0.000977      0.000000       9.77e-04
  3        0.000488       0.000000       4.88e-04
```

## Parameters

The demo uses small parameters for fast execution. These are **not secure** — they're for validation only.

| Parameter | Demo Value | Paper Value |
|-----------|-----------|-------------|
| N (ring dim) | 128 | 2¹⁴–2¹⁶ |
| Unit primes | 4 × 18-bit | 8–30 × 60-bit |
| Sprout α | 6 | 15 |
| Delta | 2¹² | 2⁴⁰ |
| Q_max | ~109 bits | ~800–1700 bits |

For secure parameters, use `make_she14()` or `make_she15()` from `params.py`.

## How Grafting differs from standard CKKS

**Standard RNS-CKKS rescaling:**
```
RS_q(ct): drops one modulus factor q where q ≈ Δ
→ Requires modulus to have a Δ-sized factor
→ All primes must be ~Δ bits
```

**Grafting rational rescaling:**
```
RS_{Q/Q'}(ct): rescales by rational Q/Q' where Q' ≈ Q/Δ
→ Q' built from fewer unit primes + different sprout
→ Primes can be any word size, Δ is independent
```

## Limitations

- **Coefficient encoding only** — uses direct coefficient embedding rather than canonical embedding with SIMD slots
- **Simplified relinearization** — uses precomputed s² polynomial instead of full digit-decomposed key switching
- **Demo parameters** — not secure for production use
- **Single-threaded Python** — not optimized for performance

## Paper reference

```
Grafting: Decoupled Scale Factors and Modulus in RNS-CKKS
Jung Hee Cheon, Jaehyung Kim, Hyeongmin Choe, Seonghak Kim,
Taeyeong Noh, Minsik Kang, Johannes Mono
ACM Conference on Computer and Communications Security (CCS) 2024
```

## License

MIT
