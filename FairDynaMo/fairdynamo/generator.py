"""Small attributed dynamic graphs for testing.

attributed_sbm: planted communities with a binary (or multi-valued) attribute,
homophily inside communities, and community-specific group mixes.

dynamic_stream: batches of changes with background churn (edge add/remove,
vertex arrival/departure, attribute flips) plus two planted events:
  * "exodus" (step steps//2): the minority-group members of community 0 lose
    most of their edges inside it and attach to community 1. Plain modularity
    barely moves, but Q_g and diversity of community 0 change sharply.
  * "merge" (from step steps//2 + 1): communities 2 and 3 densify towards
    each other over the remaining steps.
"""
from __future__ import annotations

from typing import Dict, List, Sequence

import networkx as nx
import numpy as np


def attributed_sbm(n=200, k=4, groups: Sequence = (0, 1), red_frac=0.6,
                   p_in=0.12, p_out=0.006, homophily=1.6, seed=0):
    rng = np.random.default_rng(seed)
    comm = {u: int(u * k // n) for u in range(n)}
    # community-specific group mix around red_frac
    mix = np.clip(rng.normal(red_frac, 0.15, size=k), 0.15, 0.9)
    attr = {}
    for u in range(n):
        if len(groups) == 2:
            attr[u] = groups[0] if rng.random() < mix[comm[u]] else groups[1]
        else:
            attr[u] = groups[rng.integers(len(groups))]
    G = nx.Graph()
    G.add_nodes_from(range(n))
    for u in range(n):
        for v in range(u + 1, n):
            p = p_in if comm[u] == comm[v] else p_out
            p *= homophily if attr[u] == attr[v] else 1.0 / homophily
            if rng.random() < p:
                G.add_edge(u, v, weight=1.0)
    return G, attr, comm


def dynamic_stream(G0, attr0, comm0, steps=8, churn=0.005, p_attr=0.005,
                   arrivals=2, departures=1, seed=0, planted=True) -> List[list]:
    rng = np.random.default_rng(seed)
    G = G0.copy()
    attr = dict(attr0)
    comm = dict(comm0)
    groups = sorted(set(attr.values()), key=str)
    nxt = max(G.nodes()) + 1
    batches = []
    for t in range(1, steps + 1):
        batch = []
        nodes = list(G.nodes())
        members: Dict[int, list] = {}
        for u in nodes:
            members.setdefault(comm[u], []).append(u)
        n_ch = max(1, int(churn * G.number_of_edges()))
        # background edge removals
        edges = list(G.edges())
        for i in rng.choice(len(edges), size=min(n_ch, len(edges)), replace=False):
            u, v = edges[i]
            batch.append(("-", u, v))
            G.remove_edge(u, v)
        # background additions, mostly inside planted communities
        for _ in range(n_ch):
            u = nodes[rng.integers(len(nodes))]
            if rng.random() < 0.85:
                pool = members[comm[u]]
            else:
                pool = nodes
            v = pool[rng.integers(len(pool))]
            if u != v and not G.has_edge(u, v):
                batch.append(("+", u, v))
                G.add_edge(u, v, weight=1.0)
        # attribute flips
        for u in nodes:
            if rng.random() < p_attr:
                h = groups[(groups.index(attr[u]) + 1) % len(groups)]
                batch.append(("attr", u, h))
                attr[u] = h
        # departures
        for u in rng.choice(nodes, size=departures, replace=False):
            u = int(u)
            batch.append(("node-", u))
            G.remove_node(u)
            members[comm[u]].remove(u)
        # arrivals: join a random planted community
        for _ in range(arrivals):
            c = int(rng.integers(len(members)))
            g = groups[rng.integers(len(groups))]
            u = nxt
            nxt += 1
            batch.append(("node+", u, g))
            G.add_node(u)
            attr[u] = g
            comm[u] = c
            pool = members[c]
            for v in rng.choice(pool, size=min(5, len(pool)), replace=False):
                batch.append(("+", u, int(v)))
                G.add_edge(u, int(v), weight=1.0)
            pool.append(u)
        if planted and t == steps // 2:
            batch += _exodus(G, attr, comm, members, rng)
        if planted and t > steps // 2 and 2 in members and 3 in members:
            for _ in range(n_ch):
                u = members[2][rng.integers(len(members[2]))]
                v = members[3][rng.integers(len(members[3]))]
                if not G.has_edge(u, v):
                    batch.append(("+", u, v))
                    G.add_edge(u, v, weight=1.0)
        batches.append(batch)
    return batches


def _exodus(G, attr, comm, members, rng):
    """Minority group of community 0 rewires its internal edges to community 1."""
    out = []
    c0 = members.get(0, [])
    if not c0 or 1 not in members:
        return out
    cnt = {}
    for u in c0:
        cnt[attr[u]] = cnt.get(attr[u], 0) + 1
    minority = min(cnt, key=cnt.get)
    movers = [u for u in c0 if attr[u] == minority]
    for u in movers:
        for v in list(G[u]):
            if comm.get(v) == 0 and rng.random() < 0.8:
                out.append(("-", u, v))
                G.remove_edge(u, v)
                w = members[1][rng.integers(len(members[1]))]
                if not G.has_edge(u, w):
                    out.append(("+", u, w))
                    G.add_edge(u, w, weight=1.0)
    return out
