// Copyright 2020-2025 Consensys Incorporated
// Licensed under the Apache License, Version 2.0. See the LICENSE file for details.

// Package secp384k1 efficient elliptic curve implementation for secp384k1, a 384-bit analogue of
// secp256k1 at the 192-bit security level.
//
// secp384k1: A j=0 prime-order curve with
//
//	𝔽r: r=39402006196394479212279040100143613805079739270465446667944081740274651513482206079913105805963751091320573165621457
//	𝔽p: p=39402006196394479212279040100143613805079739270465446667948293404245721771497210611414266254884915640806627986831883 (2^384 - 3474933)
//	(E/𝔽p): Y²=X³+11
//
// Rigid generation: p = 2³⁸⁴-c with the smallest c such that p is prime and p ≡ 7 mod 12;
// b is the smallest value such that #E is prime and the quadratic twist has order 3·prime
// (the best possible for j=0); G is the point with the smallest x and an even y.
// The cycle mate secq384k1: Y²=X³+10 over 𝔽r has order p.
//
// Security: estimated 191-bit level using Pollard's \rho attack with the order-6 automorphism
// (r is 384 bits)
//
// # Warning
//
// This code has not been audited and is provided as-is. In particular, there is no security guarantees such as constant time implementation or side-channel attack resistance.
package secp384k1

import (
	"math/big"

	"github.com/consensys/gnark-crypto/ecc"
	"github.com/yelhousni/secp384k1/fp"
	"github.com/yelhousni/secp384k1/fr"
)

// ID secp384k1 ID
// ID is ecc.UNKNOWN: secp384k1 is not (yet) registered in gnark-crypto's ecc.ID enum.
const ID = ecc.UNKNOWN

// aCurveCoeff is the a coefficients of the curve Y²=X³+ax+b
var aCurveCoeff fp.Element
var bCurveCoeff fp.Element

// generator of the r-torsion group
var g1Gen G1Jac

var g1GenAff G1Affine

// point at infinity
var g1Infinity G1Jac

// Parameters useful for the GLV scalar multiplication. The third roots define the
// endomorphisms ϕ₁ for <G1Affine>. lambda is such that <r, ϕ-λ> lies above
// <r> in the ring Z[ϕ]. More concretely it's the associated eigenvalue
// of ϕ₁ restricted to <G1Affine>
// see https://link.springer.com/content/pdf/10.1007/3-540-36492-7_3
var thirdRootOneG1 fp.Element
var lambdaGLV big.Int

// glvBasis stores R-linearly independent vectors (a,b), (c,d)
// in ker((u,v) → u+vλ[r]), and their determinant
var glvBasis ecc.Lattice

// g1ScalarMulChoose and g2ScalarmulChoose indicate the bitlength of the scalar
// in scalar multiplication from which it is more efficient to use the GLV
// decomposition. It is computed from the GLV basis and considers the overhead
// for the GLV decomposition. It is heuristic and may change in the future.
var g1ScalarMulChoose, g2ScalarMulChoose int

func init() {
	aCurveCoeff.SetUint64(0)
	bCurveCoeff.SetUint64(11)

	g1Gen.X.SetString("2")
	g1Gen.Y.SetString("37397767809809652435105539740328135431233953391504884757485441989259737835337178682533918210135092104262620844329686")
	g1Gen.Z.SetOne()

	g1GenAff.FromJacobian(&g1Gen)

	// (X,Y,Z) = (1,1,0)
	g1Infinity.X.SetOne()
	g1Infinity.Y.SetOne()

	thirdRootOneG1.SetString("10189811669462933436966169600812398602432585864888448215006883382229829181126767033867833389500377554720267171111081")
	lambdaGLV.SetString("25745670853124760379702636884531152289802238545592554276629194910172457822591961782614276254012612313947106603788345", 10) // ϕ(P) = [λ]P
	_r := fr.Modulus()
	ecc.PrecomputeLattice(_r, &lambdaGLV, &glvBasis)
	g1ScalarMulChoose = fr.Bits/16 + max(glvBasis.V1[0].BitLen(), glvBasis.V1[1].BitLen(), glvBasis.V2[0].BitLen(), glvBasis.V2[1].BitLen())
	g2ScalarMulChoose = fr.Bits/32 + max(glvBasis.V1[0].BitLen(), glvBasis.V1[1].BitLen(), glvBasis.V2[0].BitLen(), glvBasis.V2[1].BitLen())
}

// Generators return the generators of the r-torsion group, resp. in ker(pi-id), ker(Tr)
func Generators() (g1Jac G1Jac, g1Aff G1Affine) {
	g1Aff = g1GenAff
	g1Jac = g1Gen
	return
}

// CurveCoefficients returns the a, b coefficients of the curve equation.
func CurveCoefficients() (a, b fp.Element) {
	return aCurveCoeff, bCurveCoeff
}
