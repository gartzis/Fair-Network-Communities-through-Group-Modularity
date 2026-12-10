"""Fair DynaMo prototype.

Keeps DynaMo's skeleton (Zhuang, Chang, Li, TKDE 2021): for each batch of
changes build an intermediate partition (dissolve some communities into
singletons, add two-vertex seeds), then run Louvain from it. Changes:

1. Typed changes (Level 1): every DynaMo change type is split by the groups
   of its endpoints (ICEA-same(g), ICEA-cross, ...), plus AC (attribute change)
   and GS (group edge-share drift), which DynaMo cannot see.
2. CCEA uses the exact merge gain of the objective, from up-to-date stats,
   instead of the Prop 3 threshold. With objective "plain" this is the exact
   modularity merge test.
3. VA seeds the new vertex towards the neighbour community of largest
   objective gain (Prop 8 analogue) instead of the heaviest neighbour.
4. Level 2 fairness events on touched communities (flip, breach,
   marginalization, diversity loss, group exit). Those in ``rebuild_on`` are
   dissolved and rebuilt even when DynaMo would keep them.
5. Local moves use the fair objective (fair_louvain).
6. Refinement restarts from scratch when Q or the fairness ratio drifts, or
   when a group's edge share drifts more than ``gs_tau`` since the last
   restart (GS event).

Change format (one batch = list of tuples):
    ("+", u, v[, w])     add edge / increase weight (default w = 1)
    ("-", u, v[, w])     remove edge / decrease weight (default: remove)
    ("node+", u, g)      add vertex u with group g (add its edges with "+")
    ("node-", u)         remove vertex u and its edges
    ("attr", u, g)       vertex u changes its sensitive attribute to g
"""
from __future__ import annotations

import time
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Dict, Hashable, List, Optional, Set

import networkx as nx
import numpy as np

from .louvain import fair_louvain
from .objectives import Objective, fairness_report, make_objective
from .state import FairState
from .terms import make_terms

ALL_L2 = ("flip", "breach", "marginalization", "diversity_loss", "group_exit")


@dataclass
class StepReport:
    t: int
    typed: Counter = field(default_factory=Counter)
    level2: List[tuple] = field(default_factory=list)
    fair_merges: int = 0
    merges: int = 0
    dissolved_nodes: int = 0
    seeds: int = 0
    restarted: str = ""
    lifecycle: List[tuple] = field(default_factory=list)
    metrics: Dict[str, float] = field(default_factory=dict)
    seconds: float = 0.0


class FairDynaMo:
    def __init__(self, G0: nx.Graph, attr: Dict[Hashable, Hashable], groups=None,
                 variant: str = "fair", lam: float = 1.0, null_model: str = "kais",
                 target: Optional[str] = None,
                 rebuild_on=("breach", "marginalization", "diversity_loss", "group_exit"),
                 breach_tau: float = 0.5, div_tau: float = 0.0,
                 gs_tau: Optional[float] = 0.05,
                 refine_q: Optional[float] = 0.9, refine_f: Optional[float] = None,
                 ac_dissolve_neighbours: bool = True, handle_ac: bool = True,
                 always_restart: bool = False,
                 seed: Optional[int] = 0):
        groups = sorted(set(attr.values())) if groups is None else list(groups)
        self.terms = make_terms(groups, null_model)
        self.obj: Objective = make_objective(self.terms, variant, lam, target)
        self.rebuild_on = set(rebuild_on or ())
        self.breach_tau, self.div_tau, self.gs_tau = breach_tau, div_tau, gs_tau
        self.refine_q, self.refine_f = refine_q, refine_f
        self.ac_nbrs = ac_dissolve_neighbours
        self.handle_ac = handle_ac
        self.always_restart = always_restart   # static baseline: rerun from scratch
        self.rng = np.random.default_rng(seed)
        self.state = FairState(G0, attr, self.terms)
        self.t = 0
        self.history: List[StepReport] = []
        rep = StepReport(t=0)
        t0 = time.perf_counter()
        self._restart(rep, "init")
        rep.seconds = time.perf_counter() - t0
        rep.metrics = self.metrics()
        self.history.append(rep)

    # ------------------------------------------------------------------
    @classmethod
    def plain(cls, G0, attr, **kw):
        """DynaMo baseline: modularity only, no fairness events or GS/AC handling."""
        kw.setdefault("variant", "plain")
        kw.setdefault("rebuild_on", ())
        kw.setdefault("gs_tau", None)
        kw.setdefault("ac_dissolve_neighbours", False)
        kw.setdefault("handle_ac", False)     # DynaMo cannot see attribute changes
        return cls(G0, attr, **kw)

    def _seed(self):
        return int(self.rng.integers(1 << 31))

    def _restart(self, rep: StepReport, why: str, init=None):
        part, _ = fair_louvain(self.state, self.obj, init=init, seed=self._seed())
        self.state.set_partition(part)
        Q = self.state.totals()
        self.ref_Q = Q[0]
        self.ref_F = self.obj.value(Q)
        self.ref_shares = self.state.edge_shares()
        rep.restarted = why

    def metrics(self) -> Dict[str, float]:
        Q = self.state.totals()
        out = fairness_report(self.terms, Q)
        out["objective"] = self.obj.value(Q)
        out["n_comms"] = sum(1 for c, s in self.state.c_size.items() if s > 0)
        out["n"] = self.state.G.number_of_nodes()
        out["m"] = self.state.m
        return out

    def partition(self) -> Dict[Hashable, int]:
        return dict(self.state.part)

    # ------------------------------------------------------------------
    def _gtag(self, u, v):
        gu, gv = self.state.attr[u], self.state.attr[v]
        return f"same({gu})" if gu == gv else "cross"

    def _comm_snapshot(self):
        st = self.state
        return ({c: st.comm_vector(c) for c, s in st.c_size.items() if s > 0},
                {c: Counter(g) for c, g in st.c_groups.items()})

    def _u(self, vec):
        q = vec[self.terms.idx_kind("group")]
        return q.max() - q.min(), int(np.argmin(q))

    def _level2(self, c, before_vec, before_groups, rep: StepReport) -> Set[str]:
        st, ts = self.state, self.terms
        now = st.comm_vector(c)
        g_idx = ts.idx_kind("group")
        ev = set()
        # flip: the disadvantaged group of c changes
        gap0, arg0 = self._u(before_vec)
        gap1, arg1 = self._u(now)
        if arg0 != arg1 and gap0 > 1e-12 and gap1 > 1e-12:
            ev.add("flip")
        # breach: local fairness ratio |u(c)|/|Q(c)| worsens past tau
        q0, q1 = abs(before_vec[0]), abs(now[0])
        r0 = gap0 / q0 if q0 > 0 else 0.0
        r1 = gap1 / q1 if q1 > 0 else 0.0
        if r1 > self.breach_tau and r1 > r0 + 1e-12:
            ev.add("breach")
        # marginalization: a present group's Q_g(c) becomes negative
        for i in g_idx:
            g = ts.terms[i].group
            if st.c_groups[c].get(g, 0) > 0 and now[i] < 0 <= before_vec[i]:
                ev.add("marginalization")
        # diversity loss: Q_div(c) drops below div_tau
        d = ts.index("Q_div")
        if before_vec[d] >= self.div_tau > now[d]:
            ev.add("diversity_loss")
        # group exit: c loses its last member of some group
        for g, k in before_groups.items():
            if k > 0 and st.c_groups[c].get(g, 0) == 0 and st.c_size[c] > 0:
                ev.add("group_exit")
        for e in sorted(ev):
            rep.level2.append((e, c))
        return ev

    # ------------------------------------------------------------------
    def step(self, changes) -> StepReport:
        t0 = time.perf_counter()
        self.t += 1
        st, obj = self.state, self.obj
        rep = StepReport(t=self.t)
        before_vec, before_groups = self._comm_snapshot()
        old_part = dict(st.part)
        dissolve: Set[int] = set()
        seeds: List[tuple] = []
        merge_cands: List[tuple] = []
        touched: Set[int] = set()
        new_nodes: Set = set()
        ac_nodes: List = []

        def comms_of_nbrs(*us):
            return {st.part[v] for u in us if u in st.G for v in st.G[u]}

        for ch in changes:
            kind = ch[0]
            if kind == "node+":
                _, u, g = ch
                st.add_node(u, g)
                new_nodes.add(u)
                rep.typed[f"VA({g})"] += 1
            elif kind == "node-":
                u = ch[1]
                if u not in st.G:
                    continue
                rep.typed[f"VD({st.attr[u]})"] += 1
                c = st.part[u]
                nb = comms_of_nbrs(u)
                dissolve |= {c} | nb
                touched |= {c} | nb
                new_nodes.discard(u)
                st.remove_node(u)
            elif kind == "attr":
                _, u, h = ch
                if u not in st.G or st.attr[u] == h:
                    continue
                rep.typed[f"AC({st.attr[u]}->{h})"] += 1
                c = st.part[u]
                if self.handle_ac:
                    dissolve.add(c)
                    touched.add(c)
                if self.handle_ac and self.ac_nbrs:
                    nb = comms_of_nbrs(u)
                    dissolve |= nb
                    touched |= nb
                st.set_attr(u, h)
                ac_nodes.append(u)
            elif kind in ("+", "-"):
                u, v = ch[1], ch[2]
                w = ch[3] if len(ch) > 3 else (1.0 if kind == "+" else None)
                if u == v or u not in st.G or v not in st.G:
                    continue
                cu, cv = st.part[u], st.part[v]
                same = cu == cv
                tag = self._gtag(u, v)
                if kind == "+":
                    st.add_edge(u, v, w)
                    if u in new_nodes or v in new_nodes:
                        continue                         # handled by VA below
                    touched |= {cu, cv}
                    if same:
                        rep.typed[f"ICEA-{tag}"] += 1
                        seeds.append((u, v))
                        dissolve.add(cu)
                    else:
                        rep.typed[f"CCEA-{tag}"] += 1
                        merge_cands.append((u, v))
                else:
                    if not st.G.has_edge(u, v):
                        continue
                    st.remove_edge(u, v, w)
                    if u in new_nodes or v in new_nodes:
                        continue
                    touched |= {cu, cv}
                    if same:
                        rep.typed[f"ICED-{tag}"] += 1
                        nb = comms_of_nbrs(u, v)
                        dissolve |= {cu} | nb
                    else:
                        rep.typed[f"CCED-{tag}"] += 1    # Prop 6: keep
            else:
                raise ValueError(ch)

        Qtot = st.totals()

        # VA: pair each new vertex with the neighbour community of best gain
        for u in new_nodes:
            if u not in st.G:
                continue
            nb = {st.part[v] for v in st.G[u] if v not in new_nodes}
            dissolve |= nb
            touched |= nb
            best, best_gain = None, 0.0
            for c in nb:
                g = obj.gain(Qtot, st.insert_delta(u, c))
                if g > best_gain:
                    best, best_gain = c, g
            if best is not None:
                j = max((v for v in st.G[u] if st.part.get(v) == best),
                        key=lambda v: st.G[u][v]["weight"])
                seeds.append((u, j))

        # CCEA: exact merge gain of the objective on the updated statistics
        done = set()
        for u, v in merge_cands:
            if u not in st.G or v not in st.G:
                continue
            cu, cv = st.part[u], st.part[v]
            key = (min(cu, cv), max(cu, cv))
            if cu == cv or key in done or cu in dissolve or cv in dissolve:
                continue
            done.add(key)
            dQ = st.merge_delta(cu, cv)
            if obj.gain(Qtot, dQ) > 0:
                rep.merges += 1
                if dQ[0] <= 0:
                    rep.fair_merges += 1      # fair merge: plain DynaMo would not
                dissolve |= {cu, cv}
                seeds.append((u, v))

        # Level 2 fairness events on touched communities
        for c in touched:
            if st.c_size.get(c, 0) <= 0 or c not in before_vec:
                continue
            ev = self._level2(c, before_vec[c], before_groups.get(c, Counter()), rep)
            if ev & self.rebuild_on:
                dissolve.add(c)

        # GS: group edge-share drift since the last restart
        gs = False
        if self.gs_tau is not None:
            sh = st.edge_shares()
            for k, s in sh.items():
                if abs(s - self.ref_shares.get(k, s)) > self.gs_tau:
                    rep.typed[f"GS({k})"] += 1
                    gs = True

        if self.always_restart:
            self._restart(rep, "static")
        elif gs:
            self._restart(rep, "GS")
        else:
            init = {}
            for u, c in st.part.items():
                if c in dissolve:
                    init[u] = ("s", u)
                    rep.dissolved_nodes += 1
                else:
                    init[u] = ("c", c)
            seeded = set()
            for k, (u, v) in enumerate(seeds):
                if u in st.G and v in st.G and u not in seeded and v not in seeded:
                    init[u] = init[v] = ("seed", k)
                    seeded |= {u, v}
                    rep.seeds += 1
            part, _ = fair_louvain(st, obj, init=init, seed=self._seed())
            st.set_partition(part)
            # Refinement (DynaMo stage 3, plus a fairness trigger)
            Q = st.totals()
            why = ""
            if self.refine_q is not None and Q[0] < self.refine_q * self.ref_Q:
                why = "Q drift"
            fr = fairness_report(self.terms, Q)["F_ratio"]
            if self.refine_f is not None and fr < self.refine_f:
                why = why or "fairness drift"
            if why:
                keep_part, keep_val = dict(st.part), obj.value(Q)
                self._restart(rep, why)
                if obj.value(st.totals()) < keep_val:
                    st.set_partition(keep_part)

        rep.lifecycle = lifecycle_events(old_part, st, before_vec, self.terms)
        rep.metrics = self.metrics()
        rep.seconds = time.perf_counter() - t0
        self.history.append(rep)
        return rep


# ----------------------------------------------------------------------
def lifecycle_events(old_part, st: FairState, before_vec, terms, jac=0.3):
    """Birth/death/continue/merge/split by Jaccard matching, with fairness deltas.

    Returns tuples (event, old_ids, new_ids, dQ_vector_of_group_terms).
    """
    old = defaultdict(set)
    for u, c in old_part.items():
        old[c].add(u)
    new = st.communities()
    match_o = defaultdict(set)
    match_n = defaultdict(set)
    inv = defaultdict(set)
    for u, c in st.part.items():
        if u in old_part:
            inv[old_part[u]].add(c)
    for co, cs in inv.items():
        for cn in cs:
            a, b = old[co], new[cn]
            j = len(a & b) / len(a | b)
            if j >= jac or len(a & b) >= 0.5 * min(len(a), len(b)):
                match_o[co].add(cn)
                match_n[cn].add(co)
    g_idx = terms.idx_kind("group") + [terms.index("Q_div")]
    out = []

    def dvec(os_, ns_):
        b = sum((before_vec.get(o, 0) for o in os_), np.zeros(len(terms)))
        a = sum((st.comm_vector(n) for n in ns_), np.zeros(len(terms)))
        return np.round((a - b)[[0] + g_idx], 5)

    for cn in new:
        os_ = match_n.get(cn, set())
        if not os_:
            out.append(("birth", (), (cn,), dvec((), (cn,))))
        elif len(os_) > 1:
            out.append(("merge", tuple(sorted(os_)), (cn,), dvec(os_, (cn,))))
    for co in old:
        ns_ = match_o.get(co, set())
        if not ns_:
            out.append(("death", (co,), (), dvec((co,), ())))
        elif len(ns_) > 1:
            out.append(("split", (co,), tuple(sorted(ns_)), dvec((co,), ns_)))
        else:
            (cn,) = ns_
            if len(match_n[cn]) == 1:
                kind = "continue" if old[co] == new[cn] else (
                    "grow" if len(new[cn]) > len(old[co]) else
                    "shrink" if len(new[cn]) < len(old[co]) else "change")
                if kind != "continue":
                    out.append((kind, (co,), (cn,), dvec((co,), (cn,))))
    return out
