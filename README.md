# Isogeny Experiments in SageMath

Companion computational code for my M.S. thesis work at IISER Bhopal
(*The Algebraic Geometry of Isogenies: From Elliptic Curves to Post-Quantum Security*)
and my Mid-M.S. Thesis Presentation (*Quotients of Elliptic Curves and the $\ell^k$-Torsion Tower*).

## Contents

| File | Description |
| :--- | :--- |
| `velu_and_tower.sage` | Verifies Vélu's formulas (degrees 2, 3, and 5) and checks the $`\ell^k`$-torsion tower decomposition against direct Vélu isogenies over $`\mathbb{F}_{431^2}`$ ($`\mathrm{ord}(P) = 16`$ and $`\mathrm{ord}(Q) = 27`$). |
| `supersingular_graph_109.sage` | Computes the 54 roots of the Hasse polynomial $`H_{109}(t)`$ over $`\mathbb{F}_{109^2}`$ to recover the 9 supersingular $`j`$-invariants, constructs the 3-regular supersingular 2-isogeny graph $`G(109, 2)`$ via Vélu 2-isogenies, cross-checks edges against $`\Phi_2(j, j') = 0`$, and verifies the Ramanujan eigenvalue bound $`[-2\sqrt{2}, 2\sqrt{2}]`$. |
| `cgl_hash.py` | Zero-dependency Python 3 implementation of the Charles–Goren–Lauter (CGL) hash function on $`G(109, 2)`$ over $`\mathbb{F}_{109}(\sqrt{2})`$, using non-backtracking walks via $`\Phi_2(j, Y) / (Y - j_{\mathrm{prev}}) = 0`$. |

## Running the Scripts

The `.sage` scripts require [SageMath](https://www.sagemath.org/) (tested with SageMath 10.x); `cgl_hash.py` runs with standard Python 3:

```bash
sage velu_and_tower.sage
sage supersingular_graph_109.sage
python3 cgl_hash.py
```

All assertions should pass with zero errors and print summary verification output.

## References

- J. H. Silverman, *The Arithmetic of Elliptic Curves*, 2nd ed., GTM 106, Springer, 2009.
- J. Vélu, *Isogénies entre courbes elliptiques*, C. R. Acad. Sci. Paris 273 (1971), 238–241.
- L. De Feo, *Mathematics of Isogeny Based Cryptography*, 2017.
