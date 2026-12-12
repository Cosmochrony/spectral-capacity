This repository contains the source of the **Spectral Capacity** Cosmochrony paper
*Spectral Capacity of Finite Cayley Graphs: Central-Lift Surplus and the Failure of Binary-Polyhedral Maximality*.

The paper defines a global functional that aggregates the one-mode admissibility windows of the
**spectral admissibility programme** over all sectors of a finite Cayley graph, and asks whether it
singles out binary polyhedral groups. Version 3.0 answers that it does not.

## Version 3.0 (correction)

Versions 1.0–2.1 were titled *Spectral Capacity Functional and the Binary-Polyhedral Maximality
Conjecture*. They claimed that binary polyhedral groups maximise the penalised capacity at fixed
valence, claimed a proof for $d \in \{6, 12, 24\}$, and extended the claim to all finite subgroups
of $\mathrm{SU}(2)$ with neutral generators. Version 3.0 recomputes every value by explicit
diagonalisation of the Cayley Laplacian (`code/spectral_capacity.py`) and withdraws:

- the valence-6 maximality of $Q_8$ (former Theorem, part (i)) and the claim that every competitor
  reduces to the $\mathrm{SO}(3)$-quotient case;
- the global maximality conjecture, which is refuted;
- the maximality proposition for neutral generating sets and the "Plancherel bound" lemma used in
  its proof;
- the former valence-6 and valence-24 tables, the Step B table and its placeholder figure.

The former script typed adjacency eigenvalues by hand and carried errors; it is replaced.

## Definitions

For a finite group $G$ and a symmetric generating multiset $S$, $|S| = d$, let $L = d - A$ be the
Cayley Laplacian on $\ell^2(G)$. The **spectral capacity** is

$C(G,S)=\sum_{\lambda\in\mathrm{spec}(L),\,\lambda>0}\frac{1}{\sqrt{\lambda}}$

with multiplicity. When $S$ is a union of conjugacy classes, $L$ acts on the $\rho$-isotypic block
by $\lambda_\rho = d - \mu_\rho$, and

$C(G,S)=\sum_{\rho\in\widehat{G},\,\lambda_\rho>0}\frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}} \propto \sum_{\rho\neq 1} (\dim\rho)^2 A_\rho^{\max}$,

the Peter–Weyl aggregate of the windows $A_\rho^{\max} = c_{\mathrm{BI}}/\sqrt{\lambda_\rho}$. These windows are a
hypothesis of the framework, not a consequence of the capacity axiom [A-cap] (they presuppose an oscillatory
second-order sector); $C$ does not depend on $c_{\mathrm{BI}}$.

Eigenvalues $\lambda < d$ (constructive alignment, $\mu > 0$) inflate $C$. Two penalised variants
remove them:

$C_0(G,S)=\sum_{\lambda\ge d}\frac{1}{\sqrt{\lambda}}, \qquad C_\alpha(G,S)=\sum_{\lambda>0}\frac{e^{-\alpha\max(d-\lambda,0)}}{\sqrt{\lambda}}$.

The penalty is motivated by axiom A3 (no premature selection), not derived from it.

## Results

**Central-lift decomposition (proved).** If $\pi\colon\widetilde G\to G$ has central kernel
$\{1, z\}$ of order 2 and $\widetilde S$ generates $\widetilde G$ and contains neither $1$ nor $z$, then

$C_\alpha(\widetilde G,\widetilde S) = C_\alpha(G,\pi(\widetilde S)) + C_\alpha^{-}$, with $C_\alpha^{-} > 0$,

where $\pi(\widetilde S)$ is counted as a multiset and $C_\alpha^{-}$ is the odd-sector
(spinorial) contribution. In closed form:

- $d = 12$, $2O$ over $S_4$ (each four-cycle twice): surplus $4\sqrt{3}$ for every $\alpha$;
- $d = 24$, $2I$ over $A_5$ (five-cycles): surplus $24e^{-6\alpha}/\sqrt{18} + 36/\sqrt{28}$.

This compares a double cover only with its own quotient.

**Counterexamples to maximality.**

- $d = 6$: $Q_8$, $D_4$ and $\mathbb{Z}_8$ have the same spectrum $0, 6^4, 8^3$;
  $\mathrm{Dic}_3$ has $C_\alpha = 4.3712 > 2.6937 = C_\alpha(Q_8)$ for every $\alpha$.
- Every even valence $d = 2m$: $C_\alpha(\mathbb{Z}_n, \{\pm1,\dots,\pm m\})$ and its normalised form
  $C_{\alpha,\mathrm{sc}} = C_\alpha/(|G|\sqrt{d})$ tend to infinity as $n \to \infty$ (proved).
- $d = 24$: in normalised capacity, $A_5$ (five-cycles) exceeds $2I$ with its order-10 elements for
  every $\alpha > \alpha^\ast \approx 0.02542$, and $\mathbb{Z}_{120}$ exceeds both class-union
  generating sets of $2I$ for every $\alpha$. A generating set of $2I$ that is not a class union
  (eight elements each of orders 3, 4 and 6) exceeds both $A_5$ and $\mathbb{Z}_{120}$: capacity is
  a property of the pair $(G, S)$, not of the group.
- Neutral generators, $d = 6$: every neutral generating set of $2I$ has $C_\alpha \le 54.754$,
  while $\mathrm{Dic}_{80}$ has $C_\alpha > 92.65$ for every $\alpha$ (not every binary dihedral
  group does: $\mathrm{Dic}_3$ gives $4.37$).

**Ramanujan window.** The Ramanujan property bounds every non-trivial eigenvalue in
$[(\sqrt{d-1}-1)^2, (\sqrt{d-1}+1)^2]$. It constrains the spectrum and does not maximise $C$.

**Neutral generators.** The finite groups with faithful two-dimensional traceless generators are
classified (Klein): $Q_8$, $2O$, $2I$ and the binary dihedral groups ($2T$ is excluded), and
spectral capacity does not separate the binary dihedral groups from the others.

## Status

Spectral capacity, as defined here, does not select binary polyhedral groups. Any role in the
programme would need a different normalisation or an additional constraint, which the paper does
not supply.

## Reproducing the tables

```bash
cd code
pip install -r requirements.txt   # Python 3.11+, numpy
python spectral_capacity.py
```

The output is stored in `code/spectral_capacity_output.txt`.

## Repository structure

```
code/   # spectral_capacity.py (all table values), its output
tex/    # LaTeX sources and bibliography
out/    # compiled PDF
```

## Citation

If you reference this work, please cite:

> J. Beau, *Spectral Capacity of Finite Cayley Graphs: Central-Lift Surplus and the Failure of
> Binary-Polyhedral Maximality*, Zenodo, 2026. https://doi.org/10.5281/zenodo.18945273

## Contributions

This repository is intended as a research reference. Critical feedback, mathematical scrutiny and
independent spectral analyses are welcome; please open an issue.
