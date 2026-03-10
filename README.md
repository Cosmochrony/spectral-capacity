This repository contains the source of the **Spectral Capacity** Cosmochrony paper  
[*Spectral Capacity Functional and the Binary-Polyhedral Maximality Conjecture*](out/SpectralCapacity.pdf).

This work extends the **spectral admissibility programme** by introducing a
global functional that aggregates the admissible modal capacity across all
representation sectors of a relational Cayley graph.

While spectral admissibility characterises the maximal amplitude of individual
modes under bounded flux, the spectral capacity functional measures the
**aggregate admissible capacity of an entire relational system**.

## Core Result

For a finite group \(G\) with symmetric generating set \(S\), the **spectral capacity**
of the Cayley graph \(\Gamma(G,S)\) is defined as

\[
C(G,S)=\sum_{\rho\in\widehat{G},\,\lambda_\rho>0}\frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}}
\]

where

- \(\rho\) runs over the irreducible representations of \(G\)
- \(\lambda_\rho\) is the Laplacian eigenvalue in sector \(\rho\)
- \((\dim\rho)^2\) is the Peter–Weyl multiplicity of the sector in \(\ell^2(G)\)

This functional corresponds to the **Peter–Weyl weighted sum of admissible
mode amplitudes**:

\[
C(G,S) \propto \sum_{\rho\neq 1} (\dim\rho)^2 A_\rho^{\max}.
\]

It therefore quantifies the **total admissible spectral capacity**
of the relational substrate under bounded-flux constraints. :contentReference[oaicite:0]{index=0}

## Interference and Penalised Variants

A naive aggregation over sectors introduces an artefact:
constructive alignment between the generating set \(S\) and certain
representations can artificially lower eigenvalues and inflate capacity.

To correct for this effect, interference-penalised variants are introduced.

### Hard-threshold capacity

\[
C_0(G,S)=
\sum_{\rho\in\widehat{G},\,\lambda_\rho>0}
\frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}}
\mathbf{1}[\mu_\rho\le0]
\]

Only neutral or negatively aligned sectors contribute.

### Soft penalised capacity

\[
C_\alpha(G,S)=
\sum_{\rho\in\widehat{G},\,\lambda_\rho>0}
\frac{(\dim\rho)^2}{\sqrt{\lambda_\rho}}
e^{-\alpha \max(\mu_\rho,0)}
\]

This smoothly suppresses constructively aligned sectors while preserving
analytic continuity. :contentReference[oaicite:1]{index=1}

## Binary-Polyhedral Maximality Conjecture

Using the penalised functional \(C_\alpha\), we investigate whether
**binary polyhedral groups**

Q₈ ⊂ 2T ⊂ 2O ⊂ 2I ⊂ SU(2)


maximise spectral capacity among finite groups of comparable order
and generating-set size.

Preliminary computations at fixed valence show that the interference-penalised
functional restores the quaternionic advantage of \(Q₈\) and suggests that
binary polyhedral groups occupy privileged positions in the admissibility
hierarchy.

This motivates the **Binary-Polyhedral Maximality Conjecture**:

> Binary polyhedral groups maximise interference-penalised spectral capacity
> among finite Cayley graphs of comparable order and valence.

The conjecture is formulated in a precise and testable form.

## Conceptual Structure

Spectral Capacity integrates:

1. Spectral admissibility envelopes for individual modes
2. Peter–Weyl representation decomposition of Cayley graphs
3. Aggregation of admissible amplitudes across sectors
4. Interference effects between generating sets and representations
5. Penalised capacity functionals correcting alignment artefacts

The resulting functional provides a **global measure of admissible relational
capacity** under bounded-flux constraints.

## Ramanujan Graphs and Spectral Consistency

The Ramanujan property does not directly maximise spectral capacity.
Instead, it acts as a **spectral regularisation condition**, constraining
the eigenvalue range of admissible graphs and preventing pathological
spectral distortions.

Within Ramanujan families (such as LPS graphs), admissibility hierarchies
remain bounded and structurally meaningful.

## Status

This framework is:

- representation-theoretic
- compatible with spectral admissibility
- analytically computable for finite groups
- extensible to large-\(p\) Ramanujan graph families

It does not assume:

- particle fields
- quantum statistics
- microscopic dynamics beyond bounded relational flux.

## Repository Structure
```
paper/
├── pdf/ # Compiled Spectral Capacity PDF
├── tex/ # LaTeX sources
└── README.md
```

## Citation

If you reference this work, please cite:

> J. Beau, *Spectral Capacity Functional and the Binary-Polyhedral Maximality Conjecture*, Zenodo, 2026.

## Acknowledgements

Portions of the formal derivations, consistency checks, and editorial refinement
benefited from iterative interactions with large language models used as analytical
assistants.  
All theoretical results and interpretations remain the sole responsibility of the author.

## Contributions

This repository is intended as a research reference.

Critical feedback, mathematical scrutiny, and independent spectral analyses
are welcome.  
Please open an issue to discuss conceptual points, technical details,
or possible extensions.
