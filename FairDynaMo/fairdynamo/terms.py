"""Modularity terms.

Every quantity we track (plain modularity, group modularity, diversity, ...) is
written in one bilinear form over the same partition C:

    Q_X(C) = 1/(2m) * sum_c ( alpha^X_c - beta1^X_c * beta2^X_c / (2 M_X) )

    alpha^X_c = sum_{u,v in c} A^X_uv            (A^X_uv = a_X(g_u, g_v) * w_uv)
    beta1^X_c = sum_{u in c} s1_X(g_u) * base_X(u)
    beta2^X_c = sum_{u in c} s2_X(g_u) * base_X(u)

base_X(u) is either the degree of u in A^X ("own", KAIS null model) or the full
degree of u ("full", WWW null model). M_X is mfac_X * m_X (own) or mfac_X * m
(full). m is always the total edge weight of G.

KAIS / ICDM'25 (Gkartzios, Pitoura, Tsaparas):
    A_g keeps edges incident to group g, B_g = A_g - d_g d_g^T / 2m_g,
    Q_g = Tr(S^T B_g S) / 2m. Same for A_div (cross-group edges) and
    A_g^div (edges with exactly one endpoint in g).
WWW'25 (Fair Network Communities through Group Modularity), binary only:
    Q^g(c) = 1/2m (2 In^gg_c + In^gh_c - K^g_c K_c / 2m)
    D(c)   = 1/2m (In^RB_c - K^R_c K^B_c / m)
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Hashable, List, Sequence

import numpy as np

Group = Hashable


@dataclass(frozen=True)
class Term:
    name: str
    kind: str                      # "Q", "group", "div", "gdiv"
    group: Group | None
    a: Callable[[Group, Group], float]
    s1: Callable[[Group], float]
    s2: Callable[[Group], float]
    own: bool                      # base degree: own (A^X) or full (A)
    mfac: float = 1.0


@dataclass
class TermSet:
    groups: List[Group]
    terms: List[Term]
    null_model: str
    # Precomputed tables, filled in __post_init__.
    A: dict = field(default_factory=dict, repr=False)      # (g, h) -> T vector
    S1: dict = field(default_factory=dict, repr=False)     # g -> T vector
    S2: dict = field(default_factory=dict, repr=False)
    OWN: np.ndarray = field(default=None, repr=False)
    MFAC: np.ndarray = field(default=None, repr=False)

    def __post_init__(self):
        T = len(self.terms)
        for g in self.groups:
            self.S1[g] = np.array([t.s1(g) for t in self.terms], dtype=float)
            self.S2[g] = np.array([t.s2(g) for t in self.terms], dtype=float)
            for h in self.groups:
                self.A[(g, h)] = np.array([t.a(g, h) for t in self.terms], dtype=float)
        self.OWN = np.array([t.own for t in self.terms], dtype=bool)
        self.MFAC = np.array([t.mfac for t in self.terms], dtype=float)
        assert T > 0 and self.terms[0].kind == "Q"

    # ------------------------------------------------------------------
    def __len__(self):
        return len(self.terms)

    def index(self, name: str) -> int:
        for i, t in enumerate(self.terms):
            if t.name == name:
                return i
        raise KeyError(name)

    def idx_kind(self, kind: str) -> List[int]:
        return [i for i, t in enumerate(self.terms) if t.kind == kind]

    @property
    def names(self) -> List[str]:
        return [t.name for t in self.terms]


def _one(*_):
    return 1.0


def kais_terms(groups: Sequence[Group]) -> TermSet:
    """Q, Q_g for every g, Q_div, and Q_g^div for every g (KAIS null model).

    For a binary attribute Q_R^div == Q_B^div == Q_div, so the gdiv terms are
    only added for three or more groups.
    """
    groups = list(groups)
    terms = [Term("Q", "Q", None, _one, _one, _one, own=False)]
    for g in groups:
        terms.append(Term(f"Q_{g}", "group", g,
                          (lambda gu, gv, g=g: 1.0 if (gu == g or gv == g) else 0.0),
                          _one, _one, own=True))
    terms.append(Term("Q_div", "div", None,
                      lambda gu, gv: 1.0 if gu != gv else 0.0, _one, _one, own=True))
    if len(groups) > 2:
        for g in groups:
            terms.append(Term(f"Q_div_{g}", "gdiv", g,
                              (lambda gu, gv, g=g: 1.0 if ((gu == g) != (gv == g)) else 0.0),
                              _one, _one, own=True))
    return TermSet(groups, terms, "kais")


def www_terms(groups: Sequence[Group]) -> TermSet:
    """Q, Q^R, Q^B and D^RB with the WWW'25 global-degree null model (binary)."""
    groups = list(groups)
    if len(groups) != 2:
        raise ValueError("WWW'25 definitions are for a binary attribute")
    r, b = groups
    terms = [Term("Q", "Q", None, _one, _one, _one, own=False)]
    for g in groups:
        terms.append(Term(
            f"Q_{g}", "group", g,
            (lambda gu, gv, g=g: 1.0 if (gu == g and gv == g) else (0.5 if (gu == g or gv == g) else 0.0)),
            _one, (lambda gu, g=g: 1.0 if gu == g else 0.0), own=False))
    terms.append(Term("Q_div", "div", None,
                      lambda gu, gv: 0.5 if gu != gv else 0.0,
                      lambda gu: 1.0 if gu == r else 0.0,
                      lambda gu: 1.0 if gu == b else 0.0,
                      own=False, mfac=0.5))
    return TermSet(groups, terms, "www")


def make_terms(groups: Sequence[Group], null_model: str = "kais") -> TermSet:
    if null_model == "kais":
        return kais_terms(groups)
    if null_model == "www":
        return www_terms(groups)
    raise ValueError(null_model)
