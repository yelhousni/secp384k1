# Deterministic generation of secp384k1 (and its cycle mate secq384k1).
#
# Rules (fixed before running):
#  R1  p = 2^384 - c, c = 1, 2, 3, ... smallest such that
#        p prime, p = 1 mod 3 (j=0 ordinary + GLV/tau-NAF), p = 3 mod 4 (sqrt = x^((p+1)/4)).
#  R2  for that p, b = 1, 2, 3, ... smallest such that E_b : y^2 = x^3 + b has
#        n = #E_b prime                                  (cofactor 1, like secp256k1)
#        n' = 2p + 2 - n = 3 * prime                     (best possible quadratic twist for j=0)
#        n != p, ord_n(p) > (n-1)/100                    (no anomalous / MOV)
#      If no b qualifies, go to the next c.
#  R3  G = (x, y) with x = 1, 2, 3, ... smallest on the curve, y the even square root.
import sys, time
t0 = time.time()

def traces(p):
    x, y = [ZZ(z) for z in pari.qfbsolve(pari.Qfb(1, 1, 1), p)]
    t, v = 2*x + y, y              # t^2 + 3 v^2 = 4p
    assert t^2 + 3*v^2 == 4*p
    T = [t, (t + 3*v)//2, (t - 3*v)//2]
    return set(T + [-s for s in T])

def good_order(p, N):
    if not N.is_pseudoprime(): return False
    Nt = 2*p + 2 - N
    return Nt % 3 == 0 and (Nt // 3).is_pseudoprime()

c = 0
tested_p = 0
while True:
    c += 1
    p = 2^384 - c
    if p % 12 != 7 or not p.is_pseudoprime():
        continue
    tested_p += 1
    cands = [p + 1 - T for T in traces(p) if good_order(p, p + 1 - T)]
    if not cands:
        continue
    F = GF(p)
    found = None
    for b in range(1, 1000):
        E = EllipticCurve(F, [0, b])
        P = E.random_point()
        for N in cands:
            if (N * P).is_zero() and not P.is_zero():
                found = (b, N); break
        if found: break
    if not found:
        continue
    b, n = found
    print(f"# p candidates tested: {tested_p}, c = {c}, b = {b}, search time {time.time()-t0:.1f}s")
    break

# ---------- verification with Sage's own machinery (not our shortcut) ----------
p = ZZ(p); n = ZZ(n)
F = GF(p); E = EllipticCurve(F, [0, b])
assert p.is_prime(proof=True) and n.is_prime(proof=True)
assert E.order() == n, "order mismatch"
nt = 2*p + 2 - n
assert E.quadratic_twist().order() == nt and nt % 3 == 0 and (nt // 3).is_prime(proof=True)
assert nt % 9 != 0
assert n != p
k = Mod(p, n).multiplicative_order()
assert k > (n - 1) // 100
# minimality of b: every smaller b must fail the rule
for bb in range(1, b):
    N = EllipticCurve(F, [0, bb]).order()
    assert not (N.is_prime() and (2*p+2-N) % 3 == 0 and ((2*p+2-N)//3).is_prime()), bb
# minimality of c is by construction: the search scanned c = 1, 2, ... in order.
# generator
x = 1
while not (F(x)^3 + b).is_square():
    x += 1
y = (F(x)^3 + b).sqrt()
if ZZ(y) % 2 == 1: y = -y
G = E(x, y)
assert n * G == 0 and not G.is_zero()

# GLV / endomorphism parameters
beta = F(1).nth_root(3, all=True); beta = min([z for z in beta if z != 1], key=lambda z: ZZ(z))
lam_cands = [l for l in Integers(n)(1).nth_root(3, all=True) if l != 1]
lam = [l for l in lam_cands if E(beta * G[0], G[1]) == ZZ(l) * G][0]

# cycle mate secq384k1 over F_n with order p
Fn = GF(n)
bq = None
for bb in range(1, 1000):
    Eq = EllipticCurve(Fn, [0, bb])
    Q = Eq.random_point()
    if (p * Q).is_zero() and not Q.is_zero():
        bq = bb; break
Eq = EllipticCurve(Fn, [0, bq]); assert Eq.order() == p
ntq = 2*n + 2 - p
fq = factor(ntq, limit=2^24)

def h(z): return hex(ZZ(z))
print("p   =", h(p), "  = 2^384 -", c)
print("b   =", b)
print("n   =", h(n))
print("Gx  =", h(G[0])); print("Gy  =", h(G[1]))
print("beta=", h(beta)); print("lam =", h(lam))
print("twist order = 3 *", (nt//3).nbits(), "-bit prime")
print("embedding degree log2 ~", RR(log(k, 2)))
print("rho security (order-6 automorphism) ~ log2 sqrt(pi n/12) =", RR(log(sqrt(pi*n/12), 2)))
print("v2(p-1) =", (p-1).valuation(2), " v2(n-1) =", (n-1).valuation(2), " n mod 3 =", n % 3)
print("secq384k1: b =", bq, " order = p;  its twist small factors:", fq)
print("total time %.1fs" % (time.time()-t0))
