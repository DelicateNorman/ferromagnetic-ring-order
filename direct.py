"""Unreduced magnetic sectors. Independent numerical audit, not the certificates."""

from itertools import combinations
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def block(L, down):
    states = list(combinations(range(L), down))
    dst = {s: i for i, s in enumerate(combinations(range(L), down - 1))}
    rows = []
    cols = []
    phases = []
    for i, w in enumerate(states):
        for v in w:
            rows.append(dst[tuple(z for z in w if z != v)])
            cols.append(i)
            phases.append(np.exp(2j * np.pi * v / L))
    args = (rows, cols)
    shape = (len(dst), len(states))
    F = coo_matrix((np.ones(len(rows)), args), shape=shape).tocsr()
    G = coo_matrix((phases, args), shape=shape).tocsr()
    # Local singlet overlaps, one row per bond and spectator configuration.
    pairs = {}
    row = []
    col = []
    sign = []
    for i, w in enumerate(states):
        for v in range(L):
            z = (v + 1) % L
            if (v in w) != (z in w):
                key = (v, tuple(u for u in w if u not in (v, z)))
                row.append(pairs.setdefault(key, len(pairs)))
                col.append(i)
                sign.append(1 if v in w else -1)
    B = coo_matrix(
        (np.array(sign, dtype=float), (row, col)), shape=(len(pairs), len(states))
    ).tocsr()
    H = (B.T @ B) * 0.5
    trial = H + F.T @ F
    start = np.random.default_rng(7).normal(size=len(states))
    e, x = eigsh(trial, k=1, which="SA", tol=1e-12, v0=start)
    a = x[:, 0]
    assert np.linalg.norm(F @ a) < 1e-8 and np.linalg.norm(H @ a - e[0] * a) < 1e-8
    return H, e[0], a, G


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for L in range(4, 17, 2):
        _, E, a, G = block(L, L // 2)
        H, D, _, _ = block(L, L // 2 - 1)
        w = G @ a
        Z = np.vdot(w, w).real
        cost = np.vdot(w, H @ w - E * w).real
        assert abs(cost - (8 / 3) * (L / 4 - E) * np.sin(np.pi / L) ** 2) < 1e-8
        assert abs(E - D) < 1e-10 if L == 4 else E < D
        print(L, E, D, Z / L**2, cost / Z, flush=True)
