p = 2^384 - 3474933
n = 0xffffffffffffffffffffffffffffffffffffffffffffffff543c2d2ad7e2c5dbde01406eb73896c9be6b508b0374d0d1
b = 11
Gx, Gy = 2, 0xf2fa6b58112a14f05edaaa583ed4be80bec4d2f5545f76de0f6b0e30fdf018d66c46da173c765f53b5165086ef170ad6
beta = 0x42345ce2f70902824bab8887bf21a7b56f2b89a3a7db994f769a8fbaea75977c9fcadac3ff86c484ead9d8027a35a0a9
lam  = 0xa745e34131e1548dc2c3914390f447cb1d1f901587fdb91df95045018fe3193074f796f78e1563e183351a5edff16839
# independent: PARI ellcard (SEA) and isprime certificates
e = pari.ellinit([0,0,0,0,b], p)
print("pari #E == n:", pari.ellcard(e) == n)
print("isprime p, n (pari):", pari.isprime(p), pari.isprime(n))
print("G on curve:", (Gy^2 - Gx^3 - b) % p == 0, " y even:", Gy % 2 == 0)
print("beta^3=1:", pow(beta,3,p)==1, " lam^2+lam+1=0 mod n:", (lam^2+lam+1)%n==0)
E = EllipticCurve(GF(p),[0,b]); G = E(Gx,Gy)
print("phi(G)=lam*G:", E(beta*Gx, Gy) == lam*G)
# random-point endomorphism check
P = E.random_point(); print("phi(P)=lam*P random:", E(beta*P[0],P[1]) == lam*P)
# twist
tw = pari.ellinit([0,0,0,0,b*pari.Mod(5,p)^3],p)  # 5 nonsquare? check
print("5 is square mod p:", kronecker(5,p)==1)
# secq384k1
Eq = EllipticCurve(GF(n),[0,10]); print("secq #E == p:", pari.ellcard(pari.ellinit([0,0,0,0,10],n))==p)
ntq = 2*n+2-p; print("secq twist = 3*prime:", ntq%3==0 and is_prime(ntq//3), " 9|ntq:", ntq%9==0)
# GLV short basis for lattice {(a,c): a + c*lam = 0 mod n}
L = matrix(ZZ,[[n,0],[-lam,1]]).LLL()
print("GLV basis max entry bits:", max(abs(x) for x in L.list()).nbits())
# secq384k1 minimal b?
for bb in range(1,10):
    print(" secq b=%d order==p? %s" % (bb, pari.ellcard(pari.ellinit([0,0,0,0,bb],n))==p))
# sanity: c is < 2^32 and p mod 12
print("c bits:", ZZ(3474933).nbits(), " p mod 12 =", p % 12)
