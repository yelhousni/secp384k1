# Derive and verify all constants needed by gnark-crypto for bls24-509 and secp384k1.
import json, sys

OUT = {}

def find_z_sswu(F, A, B):
    R = PolynomialRing(F, 'xx'); xx = R.gen()
    g = xx^3 + A*xx + B
    ctr = 1
    while True:
        for Z in (F(ctr), F(-ctr)):
            if Z.is_square() or Z == F(-1): continue
            if not (g - Z).is_irreducible(): continue
            if (B / (Z*A))^3 + A*(B/(Z*A)) + B == 0: continue
            if ((B/(Z*A))^3 + A*(B/(Z*A)) + B).is_square():
                return ZZ(ctr) if Z == F(ctr) else -ZZ(ctr)
        ctr += 1

def find_z_svdw(F, A, B):
    g = lambda x: x^3 + A*x + B
    h = lambda Z: -(3*Z^2 + 4*A) / (4*g(Z))
    ctr = 1
    while True:
        for Z in (F(ctr), F(-ctr)):
            if g(Z) == 0: continue
            if h(Z) == 0: continue
            if not h(Z).is_square(): continue
            if g(Z).is_square() or g(-Z/2).is_square():
                return Z
        ctr += 1

def sswu_isogeny(E, maxdeg=13):
    """isogeny psi: E' -> E with E': y^2 = x^3 + A'x + B', A'B' != 0, smallest prime degree"""
    for l in prime_range(2, maxdeg+1):
        for phi in E.isogenies_prime_degree(l):
            Ep = phi.codomain()
            if Ep.a4() != 0 and Ep.a6() != 0 and Ep.a1() == 0 and Ep.a2() == 0 and Ep.a3() == 0:
                psi = phi.dual()
                if psi.codomain() != E:
                    psi = psi.codomain().isomorphism_to(E) * psi
                assert psi.codomain() == E and psi.domain() == Ep
                return l, Ep, psi
    return None

def isogeny_maps(psi):
    X, Y = psi.rational_maps()
    Fx = psi.domain().base_field()
    Xn, Xd = X.numerator(), X.denominator()
    R = PolynomialRing(Fx, 'x'); x = R.gen()
    # Y = y * Ny(x)/Dy(x)
    Yq = Y / psi.domain().base_field()(1)
    S = Y.parent()
    xs, ys = S.gens()
    Yn, Yd = Y.numerator(), Y.denominator()
    # move to univariate
    def uni(f, divide_y=False):
        d = f.dict()
        poly = 0
        for (i, j), c in d.items():
            if divide_y:
                assert j == 1, (i, j)
            else:
                assert j == 0
            poly += c * x^i
        return poly
    xn, xd = uni(Xn), uni(Xd)
    yn, yd = uni(Yn, True), uni(Yd)
    lc = xd.leading_coefficient(); xn, xd = xn/lc, xd/lc
    lc = yd.leading_coefficient(); yn, yd = yn/lc, yd/lc
    assert xd.is_monic() and yd.is_monic()
    return xn, xd, yn, yd

def poly_cfg(f, monic):
    c = f.list()
    if monic: c = c[:-1]
    return [hex(ZZ(a)) for a in c]

def check_iso(Ep, E, maps):
    xn, xd, yn, yd = maps
    for _ in range(5):
        P = Ep.random_point()
        if P.is_zero(): continue
        X = xn(P[0])/xd(P[0]); Y = P[1]*yn(P[0])/yd(P[0])
        assert E.is_on_curve(X, Y)

# ============================ BLS24-509 ============================
u0 = 2^51+2^44+2^41-2^37+1
r = u0^8 - u0^4 + 1
p = ZZ((u0-1)^2*r/3 + u0)
t = u0 + 1
Fp = GF(p)
b = 1
beta = 10
E = EllipticCurve(Fp, [0, b])
h1 = (p + 1 - t) // r
assert h1 * r == p + 1 - t and h1 == (u0-1)^2 // 3
R = PolynomialRing(Fp, 'X'); X = R.gen()
assert (X^24 - beta).is_irreducible()
F4 = GF(p^4, 'v', modulus=X^4 - beta); v = F4.gen()
Et = EllipticCurve(F4, [0, b*v])  # M-twist
# order of twist
def trace_k(t, p, k):
    a, b_ = 2, t
    for _ in range(k-1):
        a, b_ = b_, t*b_ - p*a
    return b_
t4 = trace_k(t, p, 4)
f4 = sqrt(ZZ((4*p^4 - t4^2)//3))
cands = [p^4 + 1 - T for T in [t4, -t4, (t4+3*f4)//2, (t4-3*f4)//2, -(t4+3*f4)//2, -(t4-3*f4)//2]]
N2 = None
Q = Et.random_point()
for N in cands:
    if N % r == 0 and (N*Q).is_zero():
        N2 = N
assert N2 is not None
h2 = N2 // r

def e4(a):
    c = a.polynomial().list() + [0]*4
    # E4 = B0 + B1 v, B = A0 + A1 u, u = v^2
    return {"B0": [str(ZZ(c[0])), str(ZZ(c[2]))], "B1": [str(ZZ(c[1])), str(ZZ(c[3]))]}

def sgn0_e4(a):
    c = a.polynomial().list() + [0]*4
    coeffs = [ZZ(c[0]), ZZ(c[2]), ZZ(c[1]), ZZ(c[3])]  # struct order B0.A0, B0.A1, B1.A0, B1.A1
    sign, zero = 0, 1
    for x in coeffs:
        s = x % 2; z = 1 if x == 0 else 0
        sign = sign | (zero & s); zero = zero & z
    return sign

# G1 generator
x = 1
while not (Fp(x)^3 + b).is_square(): x += 1
y = (Fp(x)^3 + b).sqrt()
if ZZ(y) % 2: y = -y
G1 = h1 * E(x, y)
assert not G1.is_zero() and (r*G1).is_zero()
# G2 generator
x2 = 1
while not (F4(x2)^3 + b*v).is_square(): x2 += 1
y2 = (F4(x2)^3 + b*v).sqrt()
if sgn0_e4(y2): y2 = -y2
G2 = h2 * Et(x2, y2)
assert not G2.is_zero() and (r*G2).is_zero()

# GLV on G1: phi(x,y) = (w x, y), eigenvalue lambda = u0^8 mod r
lam = ZZ(Mod(u0, r)^8)
ws = [z for z in Fp(1).nth_root(3, all=True) if z != 1]
w = [z for z in ws if E(z*G1[0], G1[1]) == lam*G1][0]
# G2 phi with w^2 (as in bls24-317)?
w2ok = Et(Fp(w)^2*G2[0], G2[1]) == lam*G2
w1ok = Et(Fp(w)*G2[0], G2[1]) == lam*G2
# psi(x,y) = (x^p * cu, y^p * cv), cu = beta^{-(p-1)/12}, cv = beta^{-(p-1)/8}
cu = Fp(beta)^(-(p-1)//12); cv = Fp(beta)^(-(p-1)//8)
psiG2 = Et(G2[0]^p * cu, G2[1]^p * cv)
assert psiG2 == (p % r) * G2, "psi eigenvalue"
assert psiG2 == u0 * G2
# untwist check: phi_untwist(x,y) = (x i^-2, y i^-3) is consistent: we validated psi already.

# hash to G1 (SSWU + isogeny)
iso = sswu_isogeny(E)
l1, Ep1, psi1 = iso
maps1 = isogeny_maps(psi1)
check_iso(Ep1, E, maps1)
Z1 = find_z_sswu(Fp, Ep1.a4(), Ep1.a6())

# hash to G2 (SvdW over F4)
A4, B4 = F4(0), b*v
Z2 = find_z_svdw(F4, A4, B4)
g = lambda xx: xx^3 + A4*xx + B4
c1 = g(Z2); c2 = -Z2/2
c3 = (-g(Z2)*(3*Z2^2 + 4*A4)).sqrt()
if sgn0_e4(c3): c3 = -c3
c4 = -4*g(Z2)/(3*Z2^2 + 4*A4)

# sbox degree for poseidon2/mimc: smallest d in {5,7,11,...} with gcd(d, r-1) = 1
dsb = [d for d in [3,5,7,9,11,13,17] if gcd(d, r-1) == 1][0]

OUT["bls24-509"] = dict(
    u0=str(u0), p=str(p), r=str(r), b=b, beta=beta, h1=str(h1), h2=str(h2),
    g1=[str(ZZ(G1[0])), str(ZZ(G1[1]))], g1_x0=x,
    g2={"X": e4(G2[0]), "Y": e4(G2[1])}, g2_x0=x2,
    thirdRootOneG1=str(ZZ(w)), lambdaGLV=str(lam), g2_phi_w2=bool(w2ok), g2_phi_w1=bool(w1ok),
    endo_u=str(ZZ(cu)), endo_v=str(ZZ(cv)),
    iso_deg=l1, isoA=hex(ZZ(Ep1.a4())), isoB=hex(ZZ(Ep1.a6())), sswuZ=int(Z1),
    iso_xnum=poly_cfg(maps1[0], False), iso_xden=poly_cfg(maps1[1], True),
    iso_ynum=poly_cfg(maps1[2], False), iso_yden=poly_cfg(maps1[3], True),
    svdw2={"z": e4(Z2), "c1": e4(c1), "c2": e4(c2), "c3": e4(c3), "c4": e4(c4)},
    sbox=dsb, v2_r=(r-1).valuation(2), p_mod_4=int(p % 4),
)

# ============================ secp384k1 ============================
p = 2^384 - 3474933
n = ZZ(0xffffffffffffffffffffffffffffffffffffffffffffffff543c2d2ad7e2c5dbde01406eb73896c9be6b508b0374d0d1)
Fp = GF(p); E = EllipticCurve(Fp, [0, 11])
assert E.order() == n
Gx, Gy = 2, ZZ(0xf2fa6b58112a14f05edaaa583ed4be80bec4d2f5545f76de0f6b0e30fdf018d66c46da173c765f53b5165086ef170ad6)
G = E(Gx, Gy)
betaS = Fp(0x42345ce2f70902824bab8887bf21a7b56f2b89a3a7db994f769a8fbaea75977c9fcadac3ff86c484ead9d8027a35a0a9)
lamS = ZZ(0xa745e34131e1548dc2c3914390f447cb1d1f901587fdb91df95045018fe3193074f796f78e1563e183351a5edff16839)
assert E(betaS*G[0], G[1]) == lamS*G
iso = sswu_isogeny(E)
secp = dict(p=str(p), n=str(n), b=11, gx=str(Gx), gy=str(Gy),
            thirdRootOneG1=str(ZZ(betaS)), lambdaGLV=str(lamS), v2_n=(n-1).valuation(2))
if iso:
    l, Ep, psi = iso
    maps = isogeny_maps(psi); check_iso(Ep, E, maps)
    secp.update(iso_deg=l, isoA=hex(ZZ(Ep.a4())), isoB=hex(ZZ(Ep.a6())),
                sswuZ=int(find_z_sswu(Fp, Ep.a4(), Ep.a6())),
                iso_xnum=poly_cfg(maps[0], False), iso_xden=poly_cfg(maps[1], True),
                iso_ynum=poly_cfg(maps[2], False), iso_yden=poly_cfg(maps[3], True))
Z = find_z_svdw(Fp, Fp(0), Fp(11))
gS = lambda xx: xx^3 + 11
c1 = gS(Z); c2 = -Z/2; c3 = (-gS(Z)*(3*Z^2)).sqrt()
if ZZ(c3) % 2: c3 = -c3
c4 = -4*gS(Z)/(3*Z^2)
secp["svdw"] = dict(z=str(ZZ(Z)), c1=str(ZZ(c1)), c2=str(ZZ(c2)), c3=str(ZZ(c3)), c4=str(ZZ(c4)))
OUT["secp384k1"] = secp

json.dump(OUT, open(sys.argv[1], "w"), indent=1, default=lambda o: int(o) if hasattr(o, "is_integer") or str(type(o)).find("Integer")>=0 else str(o))
print("bls24-509: iso deg", OUT["bls24-509"]["iso_deg"], "Z", OUT["bls24-509"]["sswuZ"], "sbox", dsb,
      "g2 phi w^2:", w2ok, "w:", w1ok, "G1 x0", x, "G2 x0", x2)
print("secp384k1: iso deg", secp.get("iso_deg"), "Z", secp.get("sswuZ"), "svdw z", secp["svdw"]["z"])
