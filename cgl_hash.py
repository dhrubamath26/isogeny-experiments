"""
Pure-Python implementation of the Charles-Goren-Lauter (CGL) hash function
on the supersingular 2-isogeny graph G(109, 2) over F_{109^2} = F_{109}(sqrt(2)).

At each step of the walk:
  - Given the current vertex j_curr and previous vertex j_prev, the classical
    modular polynomial Phi_2(j_curr, Y) is a monic cubic in Y with root j_prev.
  - Dividing out (Y - j_prev) yields a quadratic whose two roots are the two
    non-backtracking 2-isogeny neighbors of j_curr.
  - Each message bit selects one of these two neighbors in canonical order.
"""

from dataclasses import dataclass

P = 109  # 109 = 1 (mod 12), 109 = 5 (mod 8) => 2 is a non-square mod 109


@dataclass(frozen=True)
class Fp2:
    """Element a + b*sqrt(2) in F_{109^2} = F_{109}[x]/(x^2 - 2)."""

    a: int
    b: int = 0

    def __post_init__(self):
        object.__setattr__(self, "a", self.a % P)
        object.__setattr__(self, "b", self.b % P)

    def __add__(self, other):
        if isinstance(other, int):
            other = Fp2(other, 0)
        return Fp2(self.a + other.a, self.b + other.b)

    def __radd__(self, other):
        return self.__add__(other)

    def __sub__(self, other):
        if isinstance(other, int):
            other = Fp2(other, 0)
        return Fp2(self.a - other.a, self.b - other.b)

    def __rsub__(self, other):
        return Fp2(other, 0) - self

    def __neg__(self):
        return Fp2(-self.a, -self.b)

    def __mul__(self, other):
        if isinstance(other, int):
            other = Fp2(other, 0)
        # (a + b*s2)(c + d*s2) = (ac + 2bd) + (ad + bc)*s2
        return Fp2(self.a * other.a + 2 * self.b * other.b, self.a * other.b + self.b * other.a)

    def __rmul__(self, other):
        return self.__mul__(other)

    def inv(self):
        if self.a == 0 and self.b == 0:
            raise ZeroDivisionError("Cannot invert 0 in F_{p^2}")
        norm = (self.a * self.a - 2 * self.b * self.b) % P
        inv_norm = pow(norm, P - 2, P)
        return Fp2(self.a * inv_norm, -self.b * inv_norm)

    def __truediv__(self, other):
        if isinstance(other, int):
            other = Fp2(other, 0)
        return self * other.inv()

    def __pow__(self, e):
        res = Fp2(1, 0)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res

    def sqrt(self):
        """Return a square root of self in F_{109^2} (or raise ValueError)."""
        if self == Fp2(0, 0):
            return Fp2(0, 0)
        # Tonelli-Shanks in F_{p^2} (p^2 - 1 = 11880 = 8 * 1485)
        # Check Euler criterion: self^((p^2 - 1)/2) == 1
        order = P * P - 1
        if self ** (order // 2) != Fp2(1, 0):
            raise ValueError(f"{self} is not a square in F_{{{P}^2}}")
        q = order
        s = 0
        while q % 2 == 0:
            q //= 2
            s += 1
        # Find a non-square z in F_{p^2}
        z = Fp2(1, 1)
        while z ** (order // 2) != Fp2(P - 1, 0):
            z = Fp2(z.a + 1, z.b)
        m = s
        c = z**q
        t = self**q
        r = self ** ((q + 1) // 2)
        while t != Fp2(1, 0):
            i = 1
            tmp = t * t
            while tmp != Fp2(1, 0):
                tmp = tmp * tmp
                i += 1
            b = c ** (1 << (m - i - 1))
            m = i
            c = b * b
            t = t * c
            r = r * b
        assert r * r == self
        return r

    def key(self):
        """Canonical ordering key for deterministic neighbor selection."""
        return (self.a, self.b)

    def __str__(self):
        if self.b == 0:
            return f"{self.a}"
        return f"{self.a} + {self.b}*sqrt(2)"


def phi2_coeffs(j: Fp2):
    """
    Return (c2, c1, c0) such that Phi_2(j, Y) = Y^3 + c2*Y^2 + c1*Y + c0.
    """
    c2 = -j * j + Fp2(1488) * j - Fp2(162000)
    c1 = Fp2(1488) * j * j + Fp2(40773375) * j + Fp2(8748000000)
    c0 = j**3 - Fp2(162000) * j * j + Fp2(8748000000) * j - Fp2(157464000000000)
    return c2, c1, c0


def non_backtracking_neighbors(j_curr: Fp2, j_prev: Fp2):
    """
    Given current vertex j_curr and previous vertex j_prev with Phi_2(j_curr, j_prev) = 0,
    factor out (Y - j_prev) from Phi_2(j_curr, Y) and return the two remaining roots
    sorted canonically.
    """
    c2, c1, c0 = phi2_coeffs(j_curr)
    # Synthetic division of Y^3 + c2*Y^2 + c1*Y + c0 by (Y - j_prev):
    # Quotient: Y^2 + b*Y + c, Remainder: rem (must be 0)
    b = c2 + j_prev
    c = c1 + b * j_prev
    rem = c0 + c * j_prev
    assert rem == Fp2(0, 0), f"Phi_2({j_curr}, {j_prev}) != 0"

    # Solve Y^2 + b*Y + c = 0 via quadratic formula
    disc = b * b - Fp2(4) * c
    s = disc.sqrt()
    inv2 = Fp2(2).inv()
    r1 = (-b + s) * inv2
    r2 = (-b - s) * inv2
    return sorted([r1, r2], key=lambda v: v.key())


def cgl_hash(message: bytes, j_start: Fp2 = Fp2(17), j_prev: Fp2 = Fp2(41)) -> Fp2:
    """
    Hash a byte string into the supersingular j-invariants of G(109, 2).

    Default starting edge: j_prev = 41 -> j_start = 17 (both in F_109 subset F_{109^2}).
    Each bit of `message` (MSB first per byte) chooses one of the two non-backtracking
    2-isogeny neighbors.
    """
    curr, prev = j_start, j_prev
    for byte in message:
        for shift in range(7, -1, -1):
            bit = (byte >> shift) & 1
            nbrs = non_backtracking_neighbors(curr, prev)
            prev, curr = curr, nbrs[bit]
    return curr


def main():
    # Sanity check: j = 43 has a self-loop in G(109, 2), and its other two neighbors are 98 +/- 7*sqrt(2)
    loop_nbrs = non_backtracking_neighbors(Fp2(43), Fp2(43))
    assert set(loop_nbrs) == {Fp2(98, 7), Fp2(98, 102)}

    samples = [b"", b"isogeny", b"IISER Bhopal", b"CGL hash over F_{109^2}"]
    for msg in samples:
        digest = cgl_hash(msg)
        print(f"CGL({msg!r:28}) = {digest}")


if __name__ == "__main__":
    main()
