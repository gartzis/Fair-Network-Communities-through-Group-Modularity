import os
import sys

import networkx as nx
import numpy as np
import pytest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
# Reuse the repo's WWW'25 implementation as a reference oracle.
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(HERE)), "Algorithms"))

from fairdynamo.dynamo import FairDynaMo                     # noqa: E402
from fairdynamo.generator import attributed_sbm, dynamic_stream  # noqa: E402
from fairdynamo.louvain import fair_louvain                  # noqa: E402
from fairdynamo.objectives import make_objective             # noqa: E402
from fairdynamo.state import FairState                       # noqa: E402
from fairdynamo.terms import make_terms                      # noqa: E402


def rand_graph(n=60, p=0.1, groups=(0, 1), seed=1):
    rng = np.random.default_rng(seed)
    G = nx.gnp_random_graph(n, p, seed=seed)
    attr = {u: groups[rng.integers(len(groups))] for u in G}
    part = {u: int(rng.integers(6)) for u in G}
    return G, attr, part


def kais_dense(G, attr, part, keep):
    """Q_X = Tr(S^T B_X S)/2m with B_X = A_X - d_X d_X^T / 2m_X."""
    nodes = list(G)
    A = nx.to_numpy_array(G, nodelist=nodes)
    m = A.sum() / 2
    mask = np.array([[keep(attr[u], attr[v]) for v in nodes] for u in nodes], float)
    AX = A * mask
    d = AX.sum(1)
    mX = AX.sum() / 2
    B = AX - (np.outer(d, d) / (2 * mX) if mX > 0 else 0)
    k = max(part.values()) + 1
    S = np.zeros((len(nodes), k))
    for i, u in enumerate(nodes):
        S[i, part[u]] = 1
    return np.trace(S.T @ B @ S) / (2 * m)


@pytest.mark.parametrize("groups", [(0, 1), ("a", "b", "c")])
def test_kais_terms_match_matrix_definition(groups):
    G, attr, part = rand_graph(groups=groups)
    st = FairState(G, attr, make_terms(groups, "kais"), part)
    Q = st.totals()
    names = st.terms.names
    assert np.isclose(Q[0], nx.community.modularity(G, st.communities().values()))
    for g in groups:
        ref = kais_dense(G, attr, st.part, lambda a, b, g=g: a == g or b == g)
        assert np.isclose(Q[names.index(f"Q_{g}")], ref)
    assert np.isclose(Q[names.index("Q_div")], kais_dense(G, attr, st.part, lambda a, b: a != b))
    if len(groups) > 2:
        for g in groups:
            ref = kais_dense(G, attr, st.part, lambda a, b, g=g: (a == g) != (b == g))
            assert np.isclose(Q[names.index(f"Q_div_{g}")], ref)


def test_www_terms_match_repo_code():
    """Our WWW'25 Q^R, Q^B equal modularityFairness.modularityFairnessMetric."""
    from modularityFairness import modularityFairnessMetric
    G, attr, part = rand_graph()
    st = FairState(G, attr, make_terms((0, 1), "www"), part)
    comms = list(st.communities().values())
    _, _, _, red, blue = modularityFairnessMetric(G.copy(), comms, attr)
    Q = st.totals()
    assert np.isclose(Q[st.terms.index("Q_0")], sum(red))
    assert np.isclose(Q[st.terms.index("Q_1")], sum(blue))


@pytest.mark.parametrize("null", ["kais", "www"])
def test_incremental_stats(null):
    G, attr, part = rand_graph()
    st = FairState(G, attr, make_terms((0, 1), null), part)
    rng = np.random.default_rng(3)
    nxt = 1000
    for step in range(300):
        r = rng.random()
        nodes = list(st.G)
        if r < 0.35:
            u, v = rng.choice(nodes, 2, replace=False)
            st.add_edge(u, v, float(rng.integers(1, 3)))
        elif r < 0.6:
            edges = list(st.G.edges())
            if edges:
                u, v = edges[rng.integers(len(edges))]
                st.remove_edge(u, v, None if rng.random() < .5 else 1.0)
        elif r < 0.8:
            u = nodes[rng.integers(len(nodes))]
            st.set_attr(u, 1 - st.attr[u])
        elif r < 0.9:
            st.add_node(nxt, int(rng.integers(2)), community=int(rng.integers(6)))
            st.add_edge(nxt, nodes[0])
            nxt += 1
        else:
            st.remove_node(nodes[rng.integers(len(nodes))])
        if step % 25 == 0:
            st.check()
    st.check()


@pytest.mark.parametrize("variant", ["plain", "fair", "group", "div", "c-fair"])
def test_merge_and_insert_gains_are_exact(variant):
    G, attr, part = rand_graph()
    ts = make_terms((0, 1))
    obj = make_objective(ts, variant, lam=2.0)
    st = FairState(G, attr, ts, part)
    Q0 = st.totals()
    for ci, cj in [(0, 1), (2, 5), (3, 4)]:
        dQ = st.merge_delta(ci, cj)
        merged = {u: (ci if c == cj else c) for u, c in st.part.items()}
        st2 = FairState(G, attr, ts, merged)
        assert np.allclose(Q0 + dQ, st2.totals())
        if variant != "c-fair":
            assert np.isclose(obj.gain(Q0, dQ), obj.value(st2.totals()) - obj.value(Q0))
    # insertion of a singleton
    single = dict(st.part)
    single[0] = 99
    st3 = FairState(G, attr, ts, single)
    c = st3.part[next(iter(G[0]))]
    dQ = st3.insert_delta(0, c)
    moved = dict(st3.part)
    moved[0] = c
    st4 = FairState(G, attr, ts, moved)
    assert np.allclose(st3.totals() + dQ, st4.totals())


@pytest.mark.parametrize("variant", ["plain", "fair", "group", "div", "c-fair", "c-group"])
def test_louvain_tracked_totals_are_exact(variant):
    G, attr, _ = attributed_sbm(n=150, k=4, seed=2)
    ts = make_terms((0, 1))
    st = FairState(G, attr, ts)
    obj = make_objective(ts, variant, lam=1.0)
    part, Q = fair_louvain(st, obj, seed=0)
    st.set_partition(part)
    assert np.allclose(Q, st.totals())
    if variant == "plain":
        ref = nx.community.modularity(G, nx.community.louvain_communities(G, seed=0))
        assert Q[0] > ref - 0.02


def test_fair_objective_reduces_gap():
    G, attr, _ = attributed_sbm(n=300, k=5, seed=4, red_frac=0.75)
    ts = make_terms((0, 1))
    st = FairState(G, attr, ts)
    _, Qp = fair_louvain(st, make_objective(ts, "plain"), seed=0)
    _, Qf = fair_louvain(st, make_objective(ts, "fair", lam=3.0), seed=0)
    gap = lambda Q: abs(Q[1] - Q[2])
    assert gap(Qf) <= gap(Qp) + 1e-9


@pytest.mark.parametrize("variant", ["plain", "fair", "div", "group"])
def test_dynamo_runs_and_stats_stay_consistent(variant):
    G, attr, comm = attributed_sbm(n=200, k=4, seed=5)
    batches = dynamic_stream(G, attr, comm, steps=5, seed=5)
    alg = FairDynaMo(G, attr, variant=variant, lam=1.0) if variant != "plain" \
        else FairDynaMo.plain(G, attr)
    for b in batches:
        rep = alg.step(b)
        alg.state.check()
        assert set(alg.state.part) == set(alg.state.G)
        assert rep.metrics["Q"] > 0.2


def test_attribute_change_is_detected():
    G, attr, comm = attributed_sbm(n=120, k=3, seed=6)
    alg = FairDynaMo(G, attr, variant="fair")
    u = next(iter(G))
    rep = alg.step([("attr", u, 1 - attr[u])])
    assert any(k.startswith("AC(") for k in rep.typed)
    assert rep.dissolved_nodes > 0
    # plain DynaMo sees the AC change but does not dissolve neighbours
    base = FairDynaMo.plain(G, attr)
    rep2 = base.step([("attr", u, 1 - attr[u])])
    assert rep2.dissolved_nodes == 0


def _two_cliques():
    G = nx.Graph()
    attr = {}
    blocks = [(0, range(0, 6)), (1, range(6, 12)), (0, range(12, 18)), (1, range(18, 24))]
    for g, nodes in blocks:
        for u in nodes:
            attr[u] = g
        for u in nodes:
            for v in nodes:
                if u < v:
                    G.add_edge(u, v, weight=1.0)
    G.add_edge(5, 12, weight=1.0)
    G.add_edge(11, 18, weight=1.0)
    G.add_edge(17, 23, weight=1.0)
    return G, attr


def test_fair_merge_event():
    """Cross-group CCEA edges: div objective merges, plain DynaMo does not."""
    G, attr = _two_cliques()
    batch = [("+", 0, 6), ("+", 1, 7), ("+", 2, 8)]
    plain = FairDynaMo.plain(G, attr, refine_q=None)
    fair = FairDynaMo(G, attr, variant="div", lam=6.0, rebuild_on=(), gs_tau=None, refine_q=None)
    assert plain.state.part[0] != plain.state.part[6]
    assert fair.state.part[0] != fair.state.part[6]
    r0 = plain.step(batch)
    r1 = fair.step(batch)
    assert r0.merges == 0
    assert r1.fair_merges == 1
    assert fair.state.part[0] == fair.state.part[6]
    assert any(e[0] == "merge" for e in r1.lifecycle)
