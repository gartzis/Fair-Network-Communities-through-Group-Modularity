"""Multi-term (fair) Louvain that can start from any partition.

Every super-edge carries a vector of term weights and every super-node a
self-loop vector and two beta vectors, so aggregation preserves all term
totals exactly. Move gains are passed to an Objective together with the
current global totals, which makes non-linear objectives (gap, min) exact.
"""
from __future__ import annotations

from collections import defaultdict
from typing import Dict, Hashable, List, Optional

import numpy as np

from .objectives import Objective
from .state import FairState

EPS = 1e-12


class _Level:
    def __init__(self, n, T):
        self.n = n
        self.adj: List[Dict[int, np.ndarray]] = [dict() for _ in range(n)]
        self.self_loop = np.zeros((n, T))
        self.b1 = np.zeros((n, T))
        self.b2 = np.zeros((n, T))


def _level0(state: FairState):
    nodes = list(state.G.nodes())
    idx = {u: i for i, u in enumerate(nodes)}
    L = _Level(len(nodes), state.T)
    A = state.terms.A
    for u, v, w in state.G.edges(data="weight"):
        vec = A[(state.attr[u], state.attr[v])] * w
        i, j = idx[u], idx[v]
        L.adj[i][j] = vec
        L.adj[j][i] = vec
    for u in nodes:
        L.b1[idx[u]] = state.b1[u]
        L.b2[idx[u]] = state.b2[u]
    return nodes, L


def _totals(L: _Level, comm: np.ndarray, inv2M, m) -> np.ndarray:
    T = L.b1.shape[1]
    k = comm.max() + 1
    alpha = np.zeros((k, T))
    cb1 = np.zeros((k, T))
    cb2 = np.zeros((k, T))
    for i in range(L.n):
        c = comm[i]
        alpha[c] += L.self_loop[i]
        cb1[c] += L.b1[i]
        cb2[c] += L.b2[i]
        for j, w in L.adj[i].items():
            if comm[j] == c:
                alpha[c] += w          # each unordered edge seen twice
    return (alpha.sum(0) - (cb1 * cb2).sum(0) * inv2M) / (2 * m)


def _local_moves(L: _Level, comm: np.ndarray, obj: Objective, Qtot: np.ndarray,
                 inv2M, m, rng, max_passes=100):
    n, T = L.n, L.b1.shape[1]
    cb1 = np.zeros((n, T))
    cb2 = np.zeros((n, T))
    size = np.zeros(n, dtype=int)
    for i in range(n):
        cb1[comm[i]] += L.b1[i]
        cb2[comm[i]] += L.b2[i]
        size[comm[i]] += 1
    empty = [c for c in range(n) if size[c] == 0]
    moved_any = False
    for _ in range(max_passes):
        moved = False
        for i in rng.permutation(n):
            a = comm[i]
            kc = defaultdict(lambda: np.zeros(T))
            for j, w in L.adj[i].items():
                kc[comm[j]] += w
            cb1[a] -= L.b1[i]
            cb2[a] -= L.b2[i]
            size[a] -= 1

            def ins(c):
                k = kc[c] if c in kc else 0.0
                return (2 * k - (L.b1[i] * cb2[c] + cb1[c] * L.b2[i]) * inv2M) / (2 * m)

            ins_a = ins(a)
            best, best_gain, best_dQ = a, EPS, None
            for c in kc:
                if c == a:
                    continue
                dQ = ins(c) - ins_a
                g = obj.gain(Qtot, dQ)
                if g > best_gain:
                    best, best_gain, best_dQ = c, g, dQ
            if size[a] > 0 and empty:       # option: leave to a fresh community
                dQ = -ins_a
                g = obj.gain(Qtot, dQ)
                if g > best_gain:
                    best, best_gain, best_dQ = empty[-1], g, dQ
            if best != a:
                if size[best] == 0:
                    empty.pop()
                Qtot += best_dQ
                moved = moved_any = True
            comm[i] = best
            cb1[best] += L.b1[i]
            cb2[best] += L.b2[i]
            size[best] += 1
            if size[a] == 0 and best != a:
                empty.append(a)
        if not moved:
            break
    return moved_any


def _aggregate(L: _Level, comm: np.ndarray):
    labels = {c: k for k, c in enumerate(sorted(set(comm.tolist())))}
    newc = np.array([labels[c] for c in comm])
    T = L.b1.shape[1]
    N = _Level(len(labels), T)
    for i in range(L.n):
        c = newc[i]
        N.self_loop[c] += L.self_loop[i]
        N.b1[c] += L.b1[i]
        N.b2[c] += L.b2[i]
        for j, w in L.adj[i].items():
            d = newc[j]
            if d == c:
                N.self_loop[c] += w
            else:
                if d in N.adj[c]:
                    N.adj[c][d] = N.adj[c][d] + w
                else:
                    N.adj[c][d] = w.copy()
    return newc, N


def fair_louvain(state: FairState, obj: Objective,
                 init: Optional[Dict[Hashable, int]] = None,
                 seed: Optional[int] = None, max_levels: int = 50):
    """Run (fair) Louvain on state's graph, starting from ``init`` (or singletons).

    Returns (partition dict, Qtot vector). Does not modify ``state``.
    """
    rng = np.random.default_rng(seed)
    nodes, L = _level0(state)
    if L.n == 0:
        return {}, np.zeros(state.T)
    m = state.m
    if m == 0:
        return {u: i for i, u in enumerate(nodes)}, np.zeros(state.T)
    inv2M = state._inv2M()
    if init is None:
        comm = np.arange(L.n)
    else:
        lab = {}
        comm = np.array([lab.setdefault(init[u], len(lab)) for u in nodes])
    Qtot = _totals(L, comm, inv2M, m)
    member = np.arange(L.n)         # original node -> current super-node
    for level in range(max_levels):
        moved = _local_moves(L, comm, obj, Qtot, inv2M, m, rng)
        singletons = len(set(comm.tolist())) == L.n
        if not moved and singletons:
            break
        newc, L = _aggregate(L, comm)
        member = newc[member]
        comm = np.arange(L.n)
        if not moved and level > 0:
            break
    part = {u: int(member[i]) for i, u in enumerate(nodes)}
    return part, Qtot
