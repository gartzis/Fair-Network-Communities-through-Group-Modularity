"""Objectives over the vector of term totals.

An objective maps the vector Qtot (one entry per Term) to a scalar F. Louvain
moves, DynaMo merge tests and VA seeding all ask for
``gain(Qtot, dQ) = F(Qtot + dQ) - F(Qtot)``, which is exact for every
objective here, linear or not, as long as Qtot holds the current global totals.
Because each accepted move strictly increases F, Louvain still terminates.

Constrained objectives follow the Fair-Louvain style of the WWW'25 paper:
F = Q, but a move is allowed only if a fairness criterion holds.
"""
from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np

from .terms import TermSet

NEG_INF = float("-inf")


class Objective:
    name = "objective"

    def __init__(self, terms: TermSet):
        self.terms = terms

    def value(self, Q: np.ndarray) -> float:
        raise NotImplementedError

    def gain(self, Q: np.ndarray, dQ: np.ndarray) -> float:
        return self.value(Q + dQ) - self.value(Q)


class Linear(Objective):
    """F = sum_X w_X Q_X."""

    def __init__(self, terms: TermSet, weights: Dict[str, float], name="linear"):
        super().__init__(terms)
        self.w = np.zeros(len(terms))
        for k, v in weights.items():
            self.w[terms.index(k)] = v
        self.name = name

    def value(self, Q):
        return float(self.w @ Q)

    def gain(self, Q, dQ):
        return float(self.w @ dQ)


class MinTerm(Objective):
    """F = Q + lam * min_{X in idx} Q_X  (e.g. Q_min over groups, or GrDiv)."""

    def __init__(self, terms, idx: List[int], lam: float, name="min"):
        super().__init__(terms)
        self.idx, self.lam, self.name = list(idx), lam, name

    def value(self, Q):
        return float(Q[0] + self.lam * Q[self.idx].min())


class Gap(Objective):
    """F = Q - lam * (max_g Q_g - min_g Q_g)   (binary: Q - lam |Q_R - Q_B|)."""

    def __init__(self, terms, idx: List[int], lam: float, name="gap"):
        super().__init__(terms)
        self.idx, self.lam, self.name = list(idx), lam, name

    def value(self, Q):
        q = Q[self.idx]
        return float(Q[0] - self.lam * (q.max() - q.min()))


class Constrained(Objective):
    """F = Q, moves allowed only if the criterion holds (WWW Fair-Louvain style).

    criterion: "gap"   -> max_g Q_g - min_g Q_g does not increase
               "min"   -> min_g Q_g does not decrease
               "term"  -> Q_X of ``target`` does not decrease
    """

    def __init__(self, terms, idx: List[int], criterion: str, name="constrained"):
        super().__init__(terms)
        self.idx, self.criterion, self.name = list(idx), criterion, name

    def value(self, Q):
        return float(Q[0])

    def _ok(self, Q, dQ):
        q0, q1 = Q[self.idx], (Q + dQ)[self.idx]
        tol = 1e-15
        if self.criterion == "gap":
            return (q1.max() - q1.min()) <= (q0.max() - q0.min()) + tol
        if self.criterion in ("min", "term"):
            return q1.min() >= q0.min() - tol
        raise ValueError(self.criterion)

    def gain(self, Q, dQ):
        return float(dQ[0]) if self._ok(Q, dQ) else NEG_INF


# ----------------------------------------------------------------------
def make_objective(terms: TermSet, variant: str, lam: float = 1.0,
                   target: Optional[str] = None) -> Objective:
    """Variants from the design doc (KAIS null model by default).

    plain       Q                                   (DynaMo)
    group       Q + lam * min_g Q_g                 (FairDynaMo-Group)
    fair        Q - lam * (max_g Q_g - min_g Q_g)   (FairDynaMo-Fair)
    div         Q + lam * Q_div                     (FairDynaMo-Div)
    grdiv       Q + lam * min_g Q_g^div             (FairDynaMo-GrDiv; binary falls back to div)
    term        Q + lam * Q_target                  (e.g. target="Q_1")
    c-fair      maximize Q s.t. gap does not grow  (WWW constraint style)
    c-group     maximize Q s.t. min_g Q_g does not drop
    c-term      maximize Q s.t. Q_target does not drop (redModularityLouvain rule)
    """
    g_idx = terms.idx_kind("group")
    gd_idx = terms.idx_kind("gdiv")
    if variant == "plain":
        return Linear(terms, {"Q": 1.0}, name="plain")
    if variant == "group":
        return MinTerm(terms, g_idx, lam, name=f"group(l={lam})")
    if variant == "fair":
        return Gap(terms, g_idx, lam, name=f"fair(l={lam})")
    if variant == "div":
        return Linear(terms, {"Q": 1.0, "Q_div": lam}, name=f"div(l={lam})")
    if variant == "grdiv":
        if not gd_idx:
            return Linear(terms, {"Q": 1.0, "Q_div": lam}, name=f"grdiv=div(l={lam})")
        return MinTerm(terms, gd_idx, lam, name=f"grdiv(l={lam})")
    if variant == "term":
        return Linear(terms, {"Q": 1.0, target: lam}, name=f"Q+{lam}*{target}")
    if variant == "c-fair":
        return Constrained(terms, g_idx, "gap", name="c-fair")
    if variant == "c-group":
        return Constrained(terms, g_idx, "min", name="c-group")
    if variant == "c-term":
        return Constrained(terms, [terms.index(target)], "term", name=f"c-{target}")
    raise ValueError(variant)


def fairness_report(terms: TermSet, Q: np.ndarray) -> Dict[str, float]:
    """Global metrics: Q, each term, gap U, fairness ratio F = 1 - U/|Q|."""
    out = {n: float(v) for n, v in zip(terms.names, Q)}
    g_idx = terms.idx_kind("group")
    q = Q[g_idx]
    out["U"] = float(q.max() - q.min())
    out["Q_min"] = float(q.min())
    out["F_ratio"] = float(1 - out["U"] / abs(Q[0])) if Q[0] != 0 else float("nan")
    gd = terms.idx_kind("gdiv")
    if gd:
        out["Q_grdiv"] = float(Q[gd].min())
    return out
