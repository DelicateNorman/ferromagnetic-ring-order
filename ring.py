"""Separate the lowest singlet from all triplets on short even rings."""

from itertools import combinations
from math import comb
from pathlib import Path
import ctypes as ct
import sys
import numpy as np
from flint import arb, ctx
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh
from scipy.linalg import cholesky

ctx.prec = 160
Q = 1 << 24
D = Q * Q
# Rational thresholds in units of 10^-5. We want E0 < t < E1; s is the shift.
targets = {
    6: (70000, 71600),
    8: (54100, 55200),
    10: (44200, 44900),
    12: (37400, 37900),
    14: (32440, 32780),
    16: (28640, 28880),
    18: (25650, 25820),
    20: (23220, 23360),
}


def orbits(L):
    mask = (1 << L) - 1
    position = {}
    groups = []
    for p in combinations(range(L), L // 2):
        x = sum(1 << i for i in p)
        if x in position:
            continue
        seen = {}
        stab = []
        z = x
        for a in range(L):
            for b in range(2):
                y = z ^ (b * mask)
                if x == y:
                    stab.append((a, b))
                seen.setdefault(y, (a, b))
            z = ((z << 1) & mask) | (z >> (L - 1))
        for y, (a, b) in seen.items():
            assert y not in position
            position[y] = (len(groups), a, b)
        assert len(seen) * len(stab) == 2 * L
        groups.append((x, len(seen), stab))
    assert len(position) == comb(L, L // 2)
    return groups, position


def template(L, groups, position):
    rows = []
    for i, (x, d, stab) in enumerate(groups):
        edges = 0
        for u in range(L):
            if not x >> u & 1:
                continue
            for v in range(L):
                if x >> v & 1:
                    continue
                nn = int((u - v) % L in (1, L - 1))
                edges += nn
                j, a, b = position[x ^ (1 << u) ^ (1 << v)]
                rows.append((i, j, a, b, -nn, 1))
        rows.append((i, i, 0, 0, edges, L // 2))
    return np.asarray(rows, dtype=np.int32).T


def select(L, groups, spin, k):
    flip = (L // 2 - spin) % 2
    indices = np.full(len(groups), -1, dtype=np.int32)
    sizes = []
    for i, (x, d, stab) in enumerate(groups):
        if all((k * a + b * flip * (L // 2)) % L == 0 for a, b in stab):
            indices[i] = len(sizes)
            sizes.append(d)
    return indices, np.array(sizes, dtype=np.int64), flip


def singlet(L, groups, table, t):
    idx, size, f = select(L, groups, 0, L // 2)
    i, j, a, b, h, g = table
    i, j = idx[i], idx[j]
    ok = (i >= 0) & (j >= 0)
    i, j = i[ok], j[ok]
    e = ((1 - 2 * ((a + f * b) % 2)) * (h + 2 * g))[ok].astype(np.int64) * size[i]
    n = len(size)
    H = coo_matrix((e, (i, j)), shape=(n, n)).tocsr()
    assert (H - H.T).nnz == 0
    weighted = (
        H.multiply(1 / np.sqrt(size)[:, None])
        .multiply(1 / np.sqrt(size)[None, :])
        .tocsr()
    )
    rng = np.random.default_rng(11)
    val, U = eigsh(weighted, k=1, which="SA", tol=1e-11, v0=rng.normal(size=n))
    z = np.rint(U[:, 0] / np.sqrt(size) * 2**39)
    assert np.isfinite(z).all()
    w = list(map(int, z))
    num = sum(w[int(u)] * w[int(v)] * int(c) for u, v, c in zip(i, j, e))
    den = 2 * sum(int(d) * a * a for d, a in zip(size, w))
    if not den > 0 or not num * 100000 < t * den:
        raise ValueError("singlet not certified")
    print("singlet", L, n, num, den, num / den, flush=True)


def enc(x):
    n = int(x.mid().floor().unique_fmpz())
    assert abs(x - n) < 2
    return n


def triplet(L, groups, table, t, s, k, res):
    idx, size, f = select(L, groups, 1, k)
    n = len(size)
    assert 0 < n <= 6000
    i, j, a, b, h, g = table
    i, j = idx[i], idx[j]
    ok = (i >= 0) & (j >= 0)
    i, j = i[ok], j[ok]
    a = a[ok]
    scale = ((1 - 2 * ((f * b) % 2)) * (4 * h + g))[ok]
    # The 1/8 and D factor are included in the table, before multiplying by scale.
    r = np.zeros((2 * L + 1, 2 * L + 1, L), dtype=np.int64)
    im = np.zeros_like(r)
    for u in set(size):
        for v in set(size):
            mult = arb(D) / 8 * (arb(int(u)) / int(v)).sqrt()
            for shift in range(L):
                alpha = arb.pi() * (2 * shift * k) / L
                r[u, v, shift] = enc(mult * alpha.cos())
                im[u, v, shift] = enc(mult * alpha.sin())

    def matrix(m, diag):
        A = np.zeros((n, n), dtype=np.int64)
        np.add.at(A, (i, j), m[size[i], size[j], a] * scale)
        if diag:
            A[np.diag_indices(n)] -= D // 4 + (D * s) // 100000
        assert np.max(np.abs(A)) <= 1 << 54
        return A

    assert scale.size and int(np.abs(scale).max()) <= 100
    assert np.bincount(i).max() <= 101
    assert np.abs(r).max() <= D and np.abs(im).max() <= D
    # The true matrix is Hermitian. Only the lower half is used.
    A = matrix(r, True)
    B = matrix(im, False)
    H = A.astype(np.complex128)
    H.imag = B
    H /= D
    C = cholesky(H, lower=True, overwrite_a=True, check_finite=False)
    assert np.isfinite(C).all() and np.max(abs(C)) < 8
    X = np.ascontiguousarray(np.rint(C.real * Q), dtype=np.int32)
    Y = np.ascontiguousarray(np.rint(C.imag * Q), dtype=np.int32)
    error = res(n, X, Y, A, B)
    assert error >= 0
    # Conservative L1 enclosure: <=4*100 per entry contribution plus shift.
    bound = error + 401 * n * 101
    if 100000 * bound >= (s - t) * D:
        raise ValueError((L, k, "triplet not certified", error, bound / D))
    print("triplet", L, k, n, error, s / 100000 - bound / D, flush=True)
    return n


def run(L, t, s):
    assert 0 < t < s < 100000
    res = ct.CDLL(str(Path(".gram.so").resolve())).residual

    def ptr(T):
        return np.ctypeslib.ndpointer(T, ndim=2, flags="C_CONTIGUOUS")

    res.argtypes = [
        ct.c_int,
        ptr(np.int32),
        ptr(np.int32),
        ptr(np.int64),
        ptr(np.int64),
    ]
    res.restype = ct.c_int64
    groups, position = orbits(L)
    table = template(L, groups, position)
    singlet(L, groups, table, t)
    total = 0
    for k in range(L // 2 + 1):
        n = triplet(L, groups, table, t, s, k, res)
        total += n * (1 if k in (0, L // 2) else 2)
    assert 2 * total == comb(L, L // 2)
    print("PASS", L, total, t, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for L in list(map(int, sys.argv[1:])) or targets:
        run(L, *targets[L])
