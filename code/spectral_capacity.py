"""Spectral capacity of finite Cayley graphs: reproducible computation for SpectralCapacity 3.0.

Every value in the paper's tables is produced by this script. No character value is typed by hand.

For a finite group G and a symmetric generating multiset S (|S| = d), the Cayley Laplacian
L = d - A, (A f)(x) = sum_{s in S} f(x s), is diagonalised on l^2(G). The capacities are

    C_alpha(G,S) = sum over eigenvalues lam > 0 of L (with multiplicity) of
                   exp(-alpha * max(d - lam, 0)) / sqrt(lam),
    C(G,S)       = C_alpha at alpha = 0,
    C_0(G,S)     = hard threshold: sum over lam >= d (i.e. mu = d - lam <= 0) of 1/sqrt(lam),
    C_sc         = C / (|G| sqrt(d)).

When S is a union of conjugacy classes (as a multiset), L acts on the rho-isotypic block of l^2(G)
(dimension (dim rho)^2) by the scalar lambda_rho = d - mu_rho, mu_rho = (1/dim rho) sum_s chi_rho(s),
so these spectral formulas coincide with the sums over irreducible representations used in the paper.

Groups are built from unit quaternions (Q8, 2T, 2O, 2I, Dic_n, all inside SU(2)), permutations
(D4, S4, A5) or residues (Z_n). Run:  python spectral_capacity.py  (numpy only; deterministic).
"""
import itertools

import numpy as np

ALPHAS = (0.0, 0.25, 0.5, 1.0, 5.0)


# ---------------------------------------------------------------- groups

def quat_mul(a, b):
    a0, a1, a2, a3 = a
    b0, b1, b2, b3 = b
    return (a0 * b0 - a1 * b1 - a2 * b2 - a3 * b3, a0 * b1 + a1 * b0 + a2 * b3 - a3 * b2,
            a0 * b2 - a1 * b3 + a2 * b0 + a3 * b1, a0 * b3 + a1 * b2 - a2 * b1 + a3 * b0)


def qkey(q):
    return tuple(round(x, 9) + 0.0 for x in q)


def closure(gens, mul, ident, k=lambda x: x):
    elems = {k(ident): ident}
    frontier = [ident]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = mul(x, g)
                if k(y) not in elems:
                    elems[k(y)] = y
                    new.append(y)
        frontier = new
    return list(elems.values())


class Group:
    def __init__(self, name, elems, mul, k):
        self.name, self.elems, self.k = name, elems, k
        self.idx = {k(e): i for i, e in enumerate(elems)}
        self.n = n = len(elems)
        self.table = np.array([[self.idx[k(mul(a, b))] for b in elems] for a in elems])
        self.e = next(i for i in range(n) if all(self.table[i, j] == j for j in range(n)))
        self.inv = [next(j for j in range(n) if self.table[i, j] == self.e) for i in range(n)]
        self.order = [self._ord(i) for i in range(n)]

    def _ord(self, i):
        x, m = i, 1
        while x != self.e:
            x = self.table[x, i]
            m += 1
        return m

    def generated(self, S):
        reach, fr = {self.e}, [self.e]
        while fr:
            nf = []
            for x in fr:
                for s in S:
                    y = self.table[x, s]
                    if y not in reach:
                        reach.add(y)
                        nf.append(y)
            fr = nf
        return len(reach)

    def by_order(self, o):
        return [x for x in range(self.n) if self.order[x] == o]


def quat_group(name, gens):
    return Group(name, closure(gens, quat_mul, (1.0, 0.0, 0.0, 0.0), qkey), quat_mul, qkey)


def perm_group(name, gens):
    mul = lambda p, q: tuple(p[q[i]] for i in range(len(p)))
    return Group(name, closure(gens, mul, tuple(range(len(gens[0])))), mul, lambda x: x)


def cyclic(n):
    return Group(f"Z_{n}", list(range(n)), lambda a, b: (a + b) % n, lambda x: x)


I_, J_ = (0, 1, 0, 0), (0, 0, 1, 0)
H = 0.5
W = (H, H, H, H)
PHI = (1 + np.sqrt(5)) / 2
Q8 = quat_group("Q8", [I_, J_])
T2 = quat_group("2T", [I_, J_, W])
O2 = quat_group("2O", [I_, J_, W, (1 / np.sqrt(2), 1 / np.sqrt(2), 0, 0)])
I2 = quat_group("2I", [I_, J_, W, (H, PHI / 2, 1 / (2 * PHI), 0)])
D4 = perm_group("D4", [(1, 2, 3, 0), (0, 3, 2, 1)])
S4 = perm_group("S4", [(1, 0, 2, 3), (1, 2, 3, 0)])
A5 = perm_group("A5", [(1, 2, 0, 3, 4), (0, 1, 3, 4, 2)])
assert (Q8.n, T2.n, O2.n, I2.n, D4.n, S4.n, A5.n) == (8, 24, 48, 120, 8, 24, 60)


def dic(n):
    """Binary dihedral group of order 4n inside SU(2)."""
    return quat_group(f"Dic_{n}", [(np.cos(np.pi / n), np.sin(np.pi / n), 0, 0), J_])


# ---------------------------------------------------------------- capacities

def spectrum(G, S):
    A = np.zeros((G.n, G.n))
    for x in range(G.n):
        for s in S:
            A[x, G.table[x, s]] += 1
    assert np.allclose(A, A.T), "S is not symmetric"
    return len(S) - np.linalg.eigvalsh(A)


def capacities(G, S, alphas=ALPHAS):
    d = len(S)
    lam = spectrum(G, S)
    nz = lam[lam > 1e-9]
    Ca = [float(np.sum(np.exp(-a * np.maximum(d - nz, 0)) / np.sqrt(nz))) for a in alphas]
    C0 = float(np.sum(1 / np.sqrt(nz[nz >= d - 1e-9])))
    return Ca, C0


def spec_str(G, S):
    u, c = np.unique(np.round(spectrum(G, S), 6) + 0.0, return_counts=True)
    if len(u) > 8:
        return f"({len(u)} distinct values, min nonzero {u[1]:g})"
    return ", ".join(f"{x:g}^{m}" for x, m in zip(u, c))


def row(G, S, label, alphas=ALPHAS):
    d = len(S)
    Ca, C0 = capacities(G, S, alphas)
    nrm = G.n * np.sqrt(d)
    print(f"{label:<36}|G|={G.n:<4} d={d:<3} <S>={G.generated(S):<4} spectrum {spec_str(G, S)}")
    print(f"{'':<36}C_alpha  " + "  ".join(f"a={a:g}:{v:9.4f}" for a, v in zip(alphas, Ca))
          + f"   C_0:{C0:9.4f}")
    print(f"{'':<36}C_sc     " + "  ".join(f"a={a:g}:{v / nrm:9.4f}" for a, v in zip(alphas, Ca))
          + f"   C_0,sc:{C0 / nrm:9.4f}")
    return Ca, C0


# ---------------------------------------------------------------- tables

def table_d6():
    print("=== Valence d = 6 (Table tab:d6) ===")
    row(Q8, Q8.by_order(4), "Q8, S={±i,±j,±k}")
    for omit in [x for x in range(D4.n) if D4.order[x] == 2]:
        S = [x for x in range(D4.n) if x not in (D4.e, omit)]
        row(D4, S, f"D4, S = D4 minus {{e, {D4.elems[omit]}}}")
    row(cyclic(8), [1, 2, 3, 5, 6, 7], "Z8, S={±1,±2,±3}")
    S2T = T2.by_order(4)
    print(f"2T order-4 class generates a subgroup of order {T2.generated(S2T)} (= Q8)")
    row(T2, S2T, "2T, S=order-4 class (not generating)")
    D3 = dic(3)
    row(D3, D3.by_order(4), "Dic3 (order 12), S=order-4 elements")
    for n in (12, 30, 100):
        row(cyclic(n), [1, n - 1, 2, n - 2, 3, n - 3], f"Z_{n}, S={{±1,±2,±3}}")


def table_d12():
    print("\n=== Valence d = 12: 2O over S4 (Theorem) ===")
    S2O = O2.by_order(8)
    Ca2O, _ = row(O2, S2O, "2O, S=order-8 elements")
    four = [x for x in range(S4.n) if S4.order[x] == 4]
    CaS4, _ = row(S4, four * 2, "S4, 4-cycles twice (image multiset)")
    print("difference C(2O) - C(S4 multiset):", [round(float(a - b), 6) for a, b in zip(Ca2O, CaS4)],
          " 4*sqrt(3) =", round(float(4 * np.sqrt(3)), 6))


def table_d24():
    print("\n=== Valence d = 24: 2I over A5 (Table tab:d24, Theorem) ===")
    Ca10, _ = row(I2, I2.by_order(10), "2I, S=order-10 elements")
    row(I2, I2.by_order(5), "2I, S=order-5 elements")
    CaA5, _ = row(A5, A5.by_order(5), "A5, S=5-cycles")
    print("difference C(2I,ord10) - C(A5):", [round(a - b, 4) for a, b in zip(Ca10, CaA5)])
    print("closed form 24 e^{-6a}/sqrt18 + 36/sqrt28:",
          [round(float(24 * np.exp(-6 * a) / np.sqrt(18) + 36 / np.sqrt(28)), 4) for a in ALPHAS])
    print("closed form C(A5) = 18 e^{-4a}/sqrt20 + 16/sqrt30 + 25/sqrt24:",
          [round(float(18 * np.exp(-4 * a) / np.sqrt(20) + 16 / np.sqrt(30) + 25 / np.sqrt(24)), 4)
           for a in ALPHAS])
    for n in (60, 120, 480):
        S = [x for k in range(1, 13) for x in (k, n - k)]
        row(cyclic(n), S, f"Z_{n}, S={{±1,...,±12}}")
    # A5 (five-cycles) against 2I (order-10 elements): crossing of the normalised capacities
    f = lambda a: (capacities(A5, A5.by_order(5), (a,))[0][0] / A5.n
                   - capacities(I2, I2.by_order(10), (a,))[0][0] / I2.n)
    lo, hi = 0.0, 0.25
    assert f(lo) < 0 < f(hi)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    print(f"normalised A5 - 2I(ord10) changes sign at alpha* = {lo:.7f}"
          f" (2I leads for alpha < alpha*, A5 for alpha > alpha*)")
    # a generating set of 2I that is not a class union: 8 elements each of order 3, 4 and 6
    p, q = PHI / 2, 1 / (2 * PHI)
    reps = [(H, 0, -p, -q), (H, -q, 0, -p), (H, -p, q, 0), (H, -H, -H, H),
            (0, q, -p, H), (0, -p, H, q), (0, -p, -H, -q), (0, H, -q, -p),
            (-H, H, H, -H), (-H, 0, -p, -q), (-H, -q, 0, -p), (-H, -p, q, 0)]
    S = [I2.idx[qkey(x)] for x in reps]
    S = S + [I2.inv[x] for x in S]
    assert len(set(S)) == 24 and I2.generated(S) == I2.n
    print("orders in S:", sorted(I2.order[x] for x in S))
    row(I2, S, "2I, S=8 each of orders 3, 4, 6")


def neutral_counterexample():
    print("\n=== Neutral generating sets of size 6 (withdrawn proposition) ===")
    al = (0.0, 0.5, 1.0, 5.0, 50.0)
    O4 = I2.by_order(4)  # the order-4 elements of SU(2) are exactly the traceless ones
    pairs = sorted({tuple(sorted((x, I2.inv[x]))) for x in O4})
    best, count = None, 0
    for trip in itertools.combinations(pairs, 3):
        S = [y for p in trip for y in p]
        if I2.generated(S) != I2.n:
            continue
        count += 1
        v = capacities(I2, S, (0.0,))[0][0]
        if best is None or v > best[0]:
            best = (v, S)
    Ca, _ = capacities(I2, best[1], al)
    print(f"2I: {count} neutral generating 6-sets; max C (alpha=0) = {best[0]:.3f};"
          f" this set: " + ", ".join(f"a={a:g}:{v:.3f}" for a, v in zip(al, Ca)))
    for n in (3, 5, 10, 20, 40, 80):
        D = dic(n)
        j = D.idx[qkey(J_)]
        a = D.idx[qkey((np.cos(np.pi / n), np.sin(np.pi / n), 0, 0))]
        ja = D.table[j, a]
        ja2 = D.table[ja, a]
        S = [j, D.inv[j], ja, D.inv[ja], ja2, D.inv[ja2]]
        assert all(abs(D.elems[s][0]) < 1e-9 for s in S)  # traceless (neutral) generators
        Ca, C0 = capacities(D, S, al)
        print(f"Dic_{n:<3}|G|={D.n:<4}<S>={D.generated(S):<4}"
              + ", ".join(f"a={a:g}:{v:.3f}" for a, v in zip(al, Ca)) + f", C_0:{C0:.3f}")


def lift_check():
    print("\n=== Central-lift sector check: even/odd sector sizes and smallest odd eigenvalue ===")
    cases = [(Q8, Q8.by_order(4), "Q8 -> V4"), (O2, O2.by_order(8), "2O -> S4"),
             (I2, I2.by_order(10), "2I -> A5"), (I2, I2.by_order(4), "2I -> A5 (order-4)")]
    for G, S, label in cases:
        minus = G.idx[qkey((-1.0, 0.0, 0.0, 0.0))]
        # quotient group G/{±1}: classes {x, -x}; build its Cayley operator on even functions
        A = np.zeros((G.n, G.n))
        for x in range(G.n):
            for s in S:
                A[x, G.table[x, s]] += 1
        P_even = np.zeros((G.n, G.n))
        for x in range(G.n):
            mx = G.table[x, minus]
            P_even[x, x] += 0.5
            P_even[x, mx] += 0.5
        d = len(S)
        ev = np.linalg.eigvalsh(P_even @ A @ P_even + 10 * d * (np.eye(G.n) - P_even))
        ev_even = ev[ev < 5 * d]
        P_odd = np.eye(G.n) - P_even
        ev = np.linalg.eigvalsh(P_odd @ A @ P_odd + 10 * d * P_even)
        ev_odd = ev[ev < 5 * d]
        lam_odd = d - ev_odd
        print(f"{label:<22} d={d:<3} even/odd sector sizes {len(ev_even)}/{len(ev_odd)};"
              f" min odd Laplacian eigenvalue {lam_odd.min():.4f} (> 0)")


if __name__ == "__main__":
    table_d6()
    table_d12()
    table_d24()
    neutral_counterexample()
    lift_check()
