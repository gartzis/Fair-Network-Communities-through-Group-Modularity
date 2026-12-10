"""Graph + partition + per-community statistics for every term.

All updates (edge add/remove/reweight, attribute change, vertex add/remove)
are incremental: an edge change costs O(T), an attribute change of u costs
O(deg(u) * T). ``check()`` recomputes everything from scratch for testing.
"""
from __future__ import annotations

from collections import Counter, defaultdict
from itertools import count
from typing import Dict, Hashable, Iterable, Optional

import networkx as nx
import numpy as np

from .terms import TermSet

Node = Hashable


class FairState:
    def __init__(self, G: nx.Graph, attr: Dict[Node, Hashable], terms: TermSet,
                 partition: Optional[Dict[Node, int]] = None):
        self.terms = terms
        self.T = len(terms)
        self.G = nx.Graph()
        self.attr: Dict[Node, Hashable] = {}
        self._labels = count()
        for u in G.nodes():
            self.G.add_node(u)
            self.attr[u] = attr[u]
        for u, v, d in G.edges(data=True):
            if u == v:
                continue
            self.G.add_edge(u, v, weight=float(d.get("weight", 1.0)))
        if partition is None:
            partition = {u: i for i, u in enumerate(self.G.nodes())}
        self.set_partition(partition)

    # ------------------------------------------------------------------
    # full (re)build
    def set_partition(self, partition: Dict[Node, int]):
        """Relabel communities 0..k-1 and rebuild every statistic from scratch."""
        relabel = {}
        self.part = {}
        for u in self.G.nodes():
            c = partition[u]
            if c not in relabel:
                relabel[c] = len(relabel)
            self.part[u] = relabel[c]
        self._labels = count(len(relabel))
        self._rebuild()

    def _rebuild(self):
        T, ts = self.T, self.terms
        self.own_deg = {u: np.zeros(T) for u in self.G}
        self.full_deg = {u: 0.0 for u in self.G}
        self.m = 0.0
        self.m_own = np.zeros(T)
        for u, v, w in self.G.edges(data="weight"):
            a = ts.A[(self.attr[u], self.attr[v])] * w
            self.own_deg[u] += a
            self.own_deg[v] += a
            self.full_deg[u] += w
            self.full_deg[v] += w
            self.m += w
            self.m_own += a
        self.b1, self.b2 = {}, {}
        for u in self.G:
            self._node_beta(u)
        self.c_alpha = defaultdict(lambda: np.zeros(T))
        self.c_b1 = defaultdict(lambda: np.zeros(T))
        self.c_b2 = defaultdict(lambda: np.zeros(T))
        self.c_size = Counter()
        self.c_groups = defaultdict(Counter)
        for u in self.G:
            c = self.part[u]
            self.c_b1[c] += self.b1[u]
            self.c_b2[c] += self.b2[u]
            self.c_size[c] += 1
            self.c_groups[c][self.attr[u]] += 1
        for u, v, w in self.G.edges(data="weight"):
            if self.part[u] == self.part[v]:
                self.c_alpha[self.part[u]] += 2 * ts.A[(self.attr[u], self.attr[v])] * w

    def _node_beta(self, u):
        ts, g = self.terms, self.attr[u]
        base = np.where(ts.OWN, self.own_deg[u], self.full_deg[u])
        self.b1[u] = ts.S1[g] * base
        self.b2[u] = ts.S2[g] * base

    # ------------------------------------------------------------------
    # global quantities
    @property
    def M(self) -> np.ndarray:
        ts = self.terms
        return ts.MFAC * np.where(ts.OWN, self.m_own, self.m)

    def _inv2M(self):
        M = self.M
        return np.divide(1.0, 2 * M, out=np.zeros_like(M), where=M > 0)

    def comm_vector(self, c) -> np.ndarray:
        """Q_X(c) for every term X."""
        if self.m == 0:
            return np.zeros(self.T)
        return (self.c_alpha[c] - self.c_b1[c] * self.c_b2[c] * self._inv2M()) / (2 * self.m)

    def communities(self) -> Dict[int, set]:
        out = defaultdict(set)
        for u, c in self.part.items():
            out[c].add(u)
        return dict(out)

    def totals(self) -> np.ndarray:
        if self.m == 0:
            return np.zeros(self.T)
        inv = self._inv2M()
        tot = np.zeros(self.T)
        for c, s in self.c_size.items():
            if s > 0:
                tot += self.c_alpha[c] - self.c_b1[c] * self.c_b2[c] * inv
        return tot / (2 * self.m)

    def edge_shares(self) -> Dict[str, float]:
        """m_X / m for every own-degree term (group edge shares, cross share)."""
        if self.m == 0:
            return {}
        return {t.name: float(self.m_own[i] / self.m)
                for i, t in enumerate(self.terms.terms) if t.own}

    # ------------------------------------------------------------------
    # gains
    def merge_delta(self, ci, cj) -> np.ndarray:
        """Exact dQ (vector over terms) of merging communities ci and cj."""
        if ci == cj or self.m == 0:
            return np.zeros(self.T)
        small, other = (ci, cj) if self.c_size[ci] <= self.c_size[cj] else (cj, ci)
        e = np.zeros(self.T)
        for u in self.nodes_of(small):
            for v, w in self.G[u].items():
                if self.part[v] == other:
                    e += self.terms.A[(self.attr[u], self.attr[v])] * w["weight"]
        inv = self._inv2M()
        null = (self.c_b1[ci] * self.c_b2[cj] + self.c_b1[cj] * self.c_b2[ci]) * inv
        return (2 * e - null) / (2 * self.m)

    def insert_delta(self, u, c) -> np.ndarray:
        """Exact dQ of moving u (currently alone in its community) into c."""
        if self.m == 0:
            return np.zeros(self.T)
        k = np.zeros(self.T)
        for v, w in self.G[u].items():
            if self.part[v] == c:
                k += self.terms.A[(self.attr[u], self.attr[v])] * w["weight"]
        inv = self._inv2M()
        null = (self.b1[u] * self.c_b2[c] + self.c_b1[c] * self.b2[u]) * inv
        return (2 * k - null) / (2 * self.m)

    def nodes_of(self, c) -> Iterable[Node]:
        # O(n); fine for a prototype. A member index could be kept if needed.
        return [u for u, cc in self.part.items() if cc == c]

    # ------------------------------------------------------------------
    # incremental updates
    def _detach(self, u):
        c = self.part[u]
        self.c_b1[c] -= self.b1[u]
        self.c_b2[c] -= self.b2[u]

    def _attach(self, u):
        c = self.part[u]
        self.c_b1[c] += self.b1[u]
        self.c_b2[c] += self.b2[u]

    def _edge_delta(self, u, v, dw):
        a = self.terms.A[(self.attr[u], self.attr[v])] * dw
        self._detach(u)
        self._detach(v)
        self.own_deg[u] += a
        self.own_deg[v] += a
        self.full_deg[u] += dw
        self.full_deg[v] += dw
        self.m += dw
        self.m_own += a
        self._node_beta(u)
        self._node_beta(v)
        self._attach(u)
        self._attach(v)
        if self.part[u] == self.part[v]:
            self.c_alpha[self.part[u]] += 2 * a

    def add_edge(self, u, v, w=1.0):
        """Add an edge, or increase its weight if it exists. Returns old weight."""
        old = self.G[u][v]["weight"] if self.G.has_edge(u, v) else 0.0
        self.G.add_edge(u, v, weight=old + w)
        self._edge_delta(u, v, w)
        return old

    def remove_edge(self, u, v, w=None):
        """Remove an edge (w=None) or decrease its weight by w. Returns removed weight."""
        if not self.G.has_edge(u, v):
            return 0.0
        old = self.G[u][v]["weight"]
        dw = old if (w is None or w >= old) else w
        if dw >= old:
            self.G.remove_edge(u, v)
        else:
            self.G[u][v]["weight"] = old - dw
        self._edge_delta(u, v, -dw)
        return dw

    def set_attr(self, u, h):
        g = self.attr[u]
        if g == h:
            return
        ts = self.terms
        c = self.part[u]
        self._detach(u)
        for v, d in self.G[u].items():
            w, gv = d["weight"], self.attr[v]
            delta = (ts.A[(h, gv)] - ts.A[(g, gv)]) * w
            self.own_deg[u] += delta
            self._detach(v)
            self.own_deg[v] += delta
            self.m_own += delta
            if self.part[v] == c:
                self.c_alpha[c] += 2 * delta
            # v keeps its group; only its own degree changes
            self._node_beta(v)
            self._attach(v)
        self.attr[u] = h
        self.c_groups[c][g] -= 1
        if self.c_groups[c][g] == 0:
            del self.c_groups[c][g]
        self.c_groups[c][h] += 1
        self._node_beta(u)
        self._attach(u)

    def add_node(self, u, g, community: Optional[int] = None) -> int:
        if u in self.G:
            raise ValueError(f"node {u} exists")
        self.G.add_node(u)
        self.attr[u] = g
        self.own_deg[u] = np.zeros(self.T)
        self.full_deg[u] = 0.0
        self._node_beta(u)
        c = next(self._labels) if community is None else community
        self.part[u] = c
        self.c_size[c] += 1
        self.c_groups[c][g] += 1
        self._attach(u)
        return c

    def remove_node(self, u):
        for v in list(self.G[u]):
            self.remove_edge(u, v)
        c = self.part.pop(u)
        self.c_b1[c] -= self.b1.pop(u)
        self.c_b2[c] -= self.b2.pop(u)
        self.c_size[c] -= 1
        self.c_groups[c][self.attr[u]] -= 1
        if self.c_groups[c][self.attr[u]] == 0:
            del self.c_groups[c][self.attr[u]]
        if self.c_size[c] == 0:
            for d in (self.c_alpha, self.c_b1, self.c_b2, self.c_groups):
                d.pop(c, None)
            del self.c_size[c]
        del self.own_deg[u], self.full_deg[u], self.attr[u]
        self.G.remove_node(u)

    def new_label(self) -> int:
        return next(self._labels)

    # ------------------------------------------------------------------
    def check(self, atol=1e-9):
        """Assert incremental statistics equal a from-scratch rebuild."""
        snap = (self.totals().copy(), self.m, self.m_own.copy(),
                {c: self.comm_vector(c).copy() for c in self.c_size if self.c_size[c] > 0})
        other = FairState.__new__(FairState)
        other.terms, other.T, other.G, other.attr = self.terms, self.T, self.G, self.attr
        other.part = dict(self.part)
        other._rebuild()
        assert np.allclose(snap[0], other.totals(), atol=atol), (snap[0], other.totals())
        assert abs(snap[1] - other.m) < atol
        assert np.allclose(snap[2], other.m_own, atol=atol)
        for c, vec in snap[3].items():
            assert np.allclose(vec, other.comm_vector(c), atol=atol), c
        return True
