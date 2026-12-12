"""
Verification of Velu's formulas and the l^k-torsion tower decomposition.

Checks:
1. Explicit 2-isogeny on y^2 = x^3 - 30x + 56 over Q (Velu's formulas and homomorphism check).
2. Explicit Velu isogenies of degrees 3 and 5 (codomain membership, homomorphism, kernel).
3. Torsion tower decomposition vs. direct Velu over F_{431^2} for ord(P) = 16 (2^4) and ord(Q) = 27 (3^3).
"""


def tower_isogeny(E, P, l, n):
    """Factor a cyclic l^n-isogeny with kernel <P> into n steps of degree l."""
    curr_E = E
    curr_P = P
    for k in range(n):
        S = (l ** (n - 1 - k)) * curr_P
        phi = curr_E.isogeny(S)
        curr_E = phi.codomain()
        curr_P = phi(curr_P)
    return curr_E


# ---------------------------------------------------------------------------
# 1. Explicit degree-2 Velu isogeny on y^2 = x^3 - 30x + 56 over Q
# ---------------------------------------------------------------------------
E_Q = EllipticCurve(QQ, [-30, 56])
T = E_Q(4, 0)
phi2 = E_Q.isogeny(T)
E_Q_cod = phi2.codomain()

a, b, x0 = -30, 56, 4
t = 3 * x0**2 + a
w = x0 * t  # t = 18, w = 72
assert (t, w) == (18, 72)
assert (E_Q_cod.a4(), E_Q_cod.a6()) == (a - 5 * t, b - 7 * w)
assert (E_Q_cod.a4(), E_Q_cod.a6()) == (-120, -448)
assert E_Q.j_invariant() == 8000
assert E_Q_cod.j_invariant() == 8000

P_Q, Q_Q = E_Q(2, 2), E_Q(-5, 9)
assert phi2(P_Q + Q_Q) == phi2(P_Q) + phi2(Q_Q)
print("[OK] Degree-2 Velu isogeny over Q verified (j = 8000, codomain y^2 = x^3 - 120x - 448).")


# ---------------------------------------------------------------------------
# 2. Torsion tower vs. direct Velu over F_{431^2} (p = 431 = 2^4 * 3^3 - 1)
# ---------------------------------------------------------------------------
p = 431
R.<x> = PolynomialRing(GF(p))
F.<i> = GF(p**2, modulus=x**2 + 1)
E = EllipticCurve(F, [1, 0])  # y^2 = x^3 + x (supersingular, #E(F_p) = 432)

assert E.abelian_group().invariants() == (432, 432)

# 2^4-isogeny (ord(P) = 16)
while True:
    P = 27 * E.random_point()
    if 8 * P != E(0):
        break
assert P.order() == 16

E_tower_16 = tower_isogeny(E, P, 2, 4)
E_direct_16 = E.isogeny(P, algorithm="traditional").codomain()
assert E_tower_16.is_isomorphic(E_direct_16)
assert E_tower_16.j_invariant() == E_direct_16.j_invariant()
print(f"[OK] 2^4-torsion tower matches direct 16-point Velu over F_{p}^2 (j = {E_tower_16.j_invariant()}).")

# 3^3-isogeny (ord(Q) = 27)
while True:
    Q = 16 * E.random_point()
    if 9 * Q != E(0):
        break
assert Q.order() == 27

E_tower_27 = tower_isogeny(E, Q, 3, 3)
E_direct_27 = E.isogeny(Q, algorithm="traditional").codomain()
assert E_tower_27.is_isomorphic(E_direct_27)
assert E_tower_27.j_invariant() == E_direct_27.j_invariant()
print(f"[OK] 3^3-torsion tower matches direct 27-point Velu over F_{p}^2 (j = {E_tower_27.j_invariant()}).")


# ---------------------------------------------------------------------------
# 3. Velu formula checks for degrees 3 and 5
# ---------------------------------------------------------------------------
# Degree 3 on E over F_{431^2}
K3 = 9 * Q  # exact order 3
assert K3.order() == 3
phi3 = E.isogeny(K3, algorithm="traditional")
A, B = E.random_point(), E.random_point()
assert phi3(A) in phi3.codomain()
assert phi3(A + B) == phi3(A) + phi3(B)
assert all(phi3(k * K3) == phi3.codomain()(0) for k in range(3))
print("[OK] Degree-3 Velu isogeny verified (codomain, homomorphism, kernel).")

# Degree 5 on supersingular curve over F_{19^2} (p + 1 = 20, divisible by 5)
p5 = 19
R5.<x5> = PolynomialRing(GF(p5))
F5.<i5> = GF(p5**2, modulus=x5**2 + 1)
E5 = EllipticCurve(F5, [1, 0])  # #E5(F_19) = 20, E5(F_{19^2}) = (Z/20Z)^2
while True:
    K5 = 4 * E5.random_point()
    if K5 != E5(0):
        break
assert K5.order() == 5
phi5 = E5.isogeny(K5, algorithm="traditional")
A5, B5 = E5.random_point(), E5.random_point()
assert phi5(A5) in phi5.codomain()
assert phi5(A5 + B5) == phi5(A5) + phi5(B5)
assert all(phi5(k * K5) == phi5.codomain()(0) for k in range(5))
print("[OK] Degree-5 Velu isogeny verified (codomain, homomorphism, kernel).")
