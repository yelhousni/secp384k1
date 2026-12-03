# secp384k1

A 384-bit analogue of secp256k1 at the 192-bit security level, generated rigidly and
implemented in Go with the [gnark-crypto](https://github.com/Consensys/gnark-crypto) code
generator.

> **Unaudited research code.** No constant-time or side-channel guarantees (same disclaimer as
> gnark-crypto). The curve is not standardized anywhere.

## Parameters

```
p    = 2^384 - 3474933
     = 0xffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffffcafa0b
E    : y^2 = x^3 + 11
n    = 0xffffffffffffffffffffffffffffffffffffffffffffffff543c2d2ad7e2c5dbde01406eb73896c9be6b508b0374d0d1
Gx   = 0x2
Gy   = 0xf2fa6b58112a14f05edaaa583ed4be80bec4d2f5545f76de0f6b0e30fdf018d66c46da173c765f53b5165086ef170ad6
beta = 0x42345ce2f70902824bab8887bf21a7b56f2b89a3a7db994f769a8fbaea75977c9fcadac3ff86c484ead9d8027a35a0a9
lam  = 0xa745e34131e1548dc2c3914390f447cb1d1f901587fdb91df95045018fe3193074f796f78e1563e183351a5edff16839
```

`ϕ(x, y) = (β·x, y)` acts as `[λ]` on E. Cofactor 1.

## Generation rules (fixed before the search)

1. `p = 2³⁸⁴ − c` with the smallest `c` such that `p` is prime and `p ≡ 7 mod 12`
   (`p ≡ 1 mod 3` for the endomorphism, `p ≡ 3 mod 4` for cheap square roots).
2. The smallest `b` such that `E: y² = x³ + b` has prime order `n` and its quadratic twist has
   order `3·prime` (for a prime-order `j = 0` curve the twist always has a point of order 3, so
   this is the best possible), plus the MOV and anomalous checks.
3. `G` = the point with the smallest `x`, taking the even `y`.

`sage/secp384k1.sage` reproduces the search (≈7 s); `sage/check.sage` re-verifies everything
with PARI/GP independently of Sage's elliptic-curve code.

## Properties

- `n` and `p` proven prime; twist order `3 × (383-bit prime)`, not divisible by 9.
- Pollard rho with the order-6 automorphism: ≈ 2^191.0 (secp256k1 has the same ~1-bit
  shortfall at 128 bits; P-384 is ≈ 2^191.8).
- Embedding degree ≈ 2³⁸³ (no MOV), `n ≠ p`.
- GLV sub-scalars ≤ 193 bits.
- **Cycle:** `secq384k1: y² = x³ + 10` over 𝔽n has order exactly `p`, the analogue of
  secp256k1/secq256k1.

## What is implemented

Everything gnark-crypto generates for secp256k1:

- `fp`, `fr` (Montgomery arithmetic)
- G1 arithmetic, GLV scalar multiplication, multi-scalar multiplication, batch operations,
  compressed serialization
- ECDSA with public-key recovery (`ecdsa`)
- hash to curve: SSWU on an isogenous curve + **11-isogeny** (the smallest degree to a curve with
  `A·B ≠ 0`), `Z = −4`

## Status

- `go test -short ./...` passes on arm64 (Apple M5) and amd64 (under Rosetta).
- gnark-crypto generates no fuzz targets for curve packages, so none were run.

### Benchmarks (Apple M5, Go 1.27)

| | secp384k1 | secp256k1 |
|---|---|---|
| scalar mul (GLV, full width) | 110 µs | 33 µs |
| ECDSA sign | 265 µs | 95 µs |
| ECDSA verify | 130 µs | 43 µs |
| hash to curve | 60 µs | 36 µs |

The 3.3× scalar-mul gap matches the operation-count expectation
((6/4)² per field multiplication × 1.5 longer scalars ≈ 3.4×).

## Differences from upstream gnark-crypto

This module depends on upstream gnark-crypto
(`v0.22.1-0.20261130121637-f708dfb8e426`). Because the curve is not registered upstream, `ID`
is `ecc.UNKNOWN`. `gnark-crypto-patches/` contains the gnark-crypto commits (on top of
`f708dfb8e`) that add the curve to the generator itself, registered as `ecc.SECP384K1`.

## Known limitations

- No field assembly: gnark-crypto only emits Montgomery assembly for "no-carry" moduli (top word
  with spare bits). `p = 2³⁸⁴ − c` and `n` have full top words, exactly like secp256k1, so the
  arithmetic is pure Go; gnark-crypto has no pseudo-Mersenne reduction path.
- secq384k1's twist order is `3 × (88-bit prime) × (296-bit prime)` (≈148-bit twist security):
  validate points on it. secq384k1 itself is not implemented here.
- `v₂(n−1) = 4`: the cycle is not suited to FFT-based proof systems.
- The hash-to-curve suite is not an RFC 9380 registered suite.
