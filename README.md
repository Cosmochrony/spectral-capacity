This repository contains the source of the **Spectral Capacity** Cosmochrony paper  
[*Spectral Capacity Functional and the Binary-Polyhedral Maximality Conjecture*](out/SpectralCapacity.pdf).

This work extends the **spectral admissibility programme** by introducing a
global functional that aggregates admissible modal capacity across all
representation sectors of a relational Cayley graph.

While spectral admissibility constrains individual modes under bounded flux,
the spectral capacity functional measures the **total admissible capacity
of a relational structure**.

## Core Result

For a finite group $G$ with symmetric generating set $S$, the **spectral capacity**
of the Cayley graph $\Gamma(G,S)$ is defined as

$C(G,S)=\sum_{\rho\in\widehat{G},\,\lambda_\rho>0}\frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}}$

where

- $\rho$ runs over irreducible representations
- $\lambda_\rho$ is the Laplacian eigenvalue in sector $\rho$
- $(\dim\rho)^2$ is the Peter–Weyl multiplicity in $\ell^2(G)$

This functional is the **Peter–Weyl aggregation of admissibility windows**:

$C(G,S) \propto \sum_{\rho\neq 1} (\dim\rho)^2 A_\rho^{\max}$

and therefore quantifies the **global admissible spectral capacity** of the system.

## Interference and Penalised Variants

Naive aggregation introduces an artefact:  
constructive alignment between $S$ and certain representations lowers
$\lambda_\rho$ and artificially inflates capacity.

This violates the admissibility principle (no premature selection).

Two corrected functionals are introduced.

### Hard-threshold capacity

$C_0(G,S)= \sum_{\rho} \frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}} \mathbf{1}[\mu_\rho\le0]$

### Soft penalised capacity

$C_\alpha(G,S)= \sum_{\rho} \frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}} e^{-\alpha \max(\mu_\rho,0)}$

The soft variant provides a continuous and structurally faithful formulation.

## Main Theorem (Verified Valences)

The central result of the paper is an **exact algebraic proof** of
binary-cover dominance for the three valences relevant to the programme:

$d \in \{6, 12, 24\}$.

For each case, the corresponding binary polyhedral group strictly dominates
its canonical SO(3)-quotient competitor at the level of the unnormalised capacity
$C_\alpha$.

### Structure of the result

- The **bosonic sectors** of a binary group reproduce exactly the capacity
  of its SO(3) quotient:

  $C_\alpha(\text{binary},\mathrm{bosonic}) = C_\alpha(\text{quotient})$

- The **fermionic sectors** contribute a strictly positive surplus:

  $C_\alpha(\text{binary}) = C_\alpha(\text{quotient}) + C_\alpha^{\mathrm{ferm}} > C_\alpha(\text{quotient})$

- All structural differentiation between a binary group and its quotient
  is therefore carried entirely by the **fermionic surplus**

This yields strict dominance:

- $Q_8$ at $d=6$
- $2O$ over $S_4$ at $d=12$
- $2I$ over $A_5$ at $d=24$

The result is **purely algebraic** and relies only on classical character tables.

## Conceptual Mechanism

The maximality mechanism decomposes into three structural ingredients:

1. **Neutral-generator structure**  
   Binary groups admit generating sets with $\chi_\rho(s)=0$, preventing
   artificial spectral inflation

2. **Bosonic invariance under SU(2) → SO(3)**  
   Quotienting preserves all bosonic contributions exactly

3. **Fermionic surplus**  
   Spinorial sectors add strictly positive capacity unavailable in SO(3)

This explains why binary covers systematically dominate their quotients.

## Dicyclic Exclusion

Binary dihedral groups $\mathrm{Dic}_n$ are excluded structurally.

Their generating axes are confined to a plane, leading to:

- non-negative adjoint alignment $\mu_{\mathrm{adj}} \ge 0$
- absence of exponential growth under penalisation

This prevents them from competing with isotropic binary polyhedral groups.

## Global Conjecture

The general conjecture is:

> For every admissible valence $d$, the binary polyhedral group $G_{\mathrm{bp}}(d)$
> uniquely maximises $C_\alpha(G,S)$ among all groups with $|S|=d$.

The proof is complete for $d \in \{6,12,24\}$ and reduces in general to:

- classification of neutral generating sets
- exclusion of dicyclic configurations

## Ramanujan Property

The Ramanujan property does not maximise $C_\alpha$ directly.

It acts as a **spectral consistency condition**:

- prevents artificial eigenvalue collapse
- ensures that capacity reflects genuine structure rather than artefacts

## Status

The framework is:

- fully representation-theoretic
- analytically closed for $d \in \{6,12,24\}$
- structurally grounded in SU(2) representation theory
- consistent with the spectral admissibility programme

It does not assume:

- particle ontology
- quantum postulates
- external dynamics beyond bounded flux

## Repository Structure
```
paper/
├── pdf/ # Compiled Spectral Capacity paper
├── tex/ # LaTeX sources
└── README.md
```

## Citation

If you reference this work, please cite:

> J. Beau, *Spectral Capacity Functional and the Binary-Polyhedral Maximality Conjecture*, Zenodo, 2026.

## Contributions

This repository is intended as a research reference.

Critical feedback, mathematical scrutiny, and independent spectral analyses
are welcome.  
Please open an issue to discuss conceptual points, technical details,
or possible extensions.
