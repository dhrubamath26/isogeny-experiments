"""
Construction and spectral verification of the supersingular 2-isogeny graph G(109, 2).

Checks:
1. Roots of the Hasse polynomial H_{109}(t) = sum_{i=0}^{54} C(54, i)^2 t^i in F_{109^2}
   yield the 9 supersingular j-invariants in F_{109}(sqrt(2)).
2. Building G(109, 2) via Velu 2-isogenies gives a 3-regular, symmetric, connected graph
   with a self-loop at j = 43.
3. Edges match the roots of the classical modular polynomial Phi_2(j, j') = 0.
4. All non-trivial eigenvalues lie strictly within the Ramanujan bound [-2*sqrt(2), 2*sqrt(2)].
"""

p = 109
m = (p - 1) // 2  # 54

R.<x> = PolynomialRing(GF(p))
# 2 is a non-square mod 109 (109 = 5 mod 8), so F_{109^2} = F_{109}(sqrt(2))
assert kronecker(2, p) == -1
F.<s2> = GF(p**2, modulus=x**2 - 2)

# ---------------------------------------------------------------------------
# 1. Hasse polynomial H_{109}(t) and supersingular j-invariants
# ---------------------------------------------------------------------------
Rt.<t> = PolynomialRing(F)
H_p = sum((binomial(m, i) ** 2) * t**i for i in range(m + 1))
roots = [r for r, mult in H_p.roots()]
assert len(roots) == 54

ss_j = sorted(
    set(256 * (lam**2 - lam + 1) ** 3 / (lam**2 * (lam - 1) ** 2) for lam in roots),
    key=str,
)
assert len(ss_j) == 9
print(f"[OK] H_{p}(t) has 54 roots in F_{p}^2 yielding {len(ss_j)} supersingular j-invariants:")
for j in ss_j:
    print(f"     j = {j}")


# ---------------------------------------------------------------------------
# 2. Construct G(109, 2) via Velu 2-isogenies
# ---------------------------------------------------------------------------
idx = {j: k for k, j in enumerate(ss_j)}
A = matrix(ZZ, len(ss_j), len(ss_j))

for j in ss_j:
    E = EllipticCurve(j=j)
    # 2-torsion points of order 2
    two_tors = [P for P in E(0).division_points(2) if P != E(0)]
    assert len(two_tors) == 3
    for T in two_tors:
        j_cod = E.isogeny(T).codomain().j_invariant()
        A[idx[j], idx[j_cod]] += 1

# Verify 3-regularity, symmetry, connectivity, and self-loop at j = 43
assert all(sum(A.row(k)) == 3 for k in range(len(ss_j)))
assert A.is_symmetric()
assert A[idx[F(43)], idx[F(43)]] == 1

G = Graph(A, loops=True, multiedges=True)
assert G.is_connected()
print("[OK] G(109, 2) via Velu 2-isogenies is 3-regular, symmetric, connected, with a loop at j = 43.")


# ---------------------------------------------------------------------------
# 3. Cross-check against the classical modular polynomial Phi_2(X, Y) = 0
# ---------------------------------------------------------------------------
# Phi_2(X, Y) = X^3 + Y^3 - X^2 Y^2 + 1488(X^2 Y + X Y^2)
#               - 162000(X^2 + Y^2) + 40773375 X Y + 8748000000(X + Y) - 157464000000000
Ry.<Y> = PolynomialRing(F)


def phi2_poly(X):
    return (
        X**3
        + Y**3
        - X**2 * Y**2
        + 1488 * (X**2 * Y + X * Y**2)
        - 162000 * (X**2 + Y**2)
        + 40773375 * X * Y
        + 8748000000 * (X + Y)
        - 157464000000000
    )


for j in ss_j:
    poly = phi2_poly(j)
    nbr_mults = dict(poly.roots())
    for j2 in ss_j:
        expected = nbr_mults.get(j2, 0)
        assert A[idx[j], idx[j2]] == expected

print("[OK] Adjacency matrix matches Phi_2(j, j') = 0 with multiplicities.")


# ---------------------------------------------------------------------------
# 4. Eigenvalues and Ramanujan bound [-2*sqrt(2), 2*sqrt(2)]
# ---------------------------------------------------------------------------
eigs = sorted([float(ev.real()) for ev in A.change_ring(RDF).eigenvalues()], reverse=True)
bound = float(2 * sqrt(2))
assert abs(eigs[0] - 3.0) < 1e-9
assert all(abs(ev) <= bound + 1e-9 for ev in eigs[1:])
print("[OK] Eigenvalues of G(109, 2):", [round(ev, 2) for ev in eigs])
print(f"[OK] Non-trivial eigenvalues lie in [{min(eigs[1:]):.2f}, {max(eigs[1:]):.2f}] subset [-{bound:.2f}, {bound:.2f}].")
