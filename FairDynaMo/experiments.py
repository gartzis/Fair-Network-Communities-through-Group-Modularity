"""Compare static Louvain, static fair Louvain, DynaMo and fair DynaMo variants
on small attributed dynamic graphs.

    python experiments.py [--n 300] [--steps 8] [--seeds 3] [--out results.md]
"""
from __future__ import annotations

import argparse
import os
import sys
from collections import Counter, defaultdict

import numpy as np
from sklearn.metrics import normalized_mutual_info_score as nmi

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fairdynamo.dynamo import FairDynaMo  # noqa: E402
from fairdynamo.generator import attributed_sbm, dynamic_stream  # noqa: E402


def methods(variant, lam):
    return {
        "Louvain (static)": dict(cls="plain", always_restart=True),
        "DynaMo": dict(cls="plain"),
        f"Fair Louvain {variant} (static)": dict(variant=variant, lam=lam, always_restart=True),
        f"FairDynaMo-{variant}": dict(variant=variant, lam=lam),
    }


def build(G, attr, spec, seed):
    spec = dict(spec)
    if spec.pop("cls", None) == "plain":
        return FairDynaMo.plain(G, attr, seed=seed, **spec)
    return FairDynaMo(G, attr, seed=seed, **spec)


def run(n, steps, seeds, variant, lam, groups, n_comms=16, churn=0.002):
    agg = defaultdict(lambda: defaultdict(list))
    events = defaultdict(Counter)
    for s in range(seeds):
        G, attr, comm = attributed_sbm(n=n, k=n_comms, groups=groups, seed=100 + s, red_frac=0.7,
                                       p_in=0.3, p_out=0.002)
        batches = dynamic_stream(G, attr, comm, steps=steps, churn=churn, seed=200 + s)
        algs = {name: build(G, attr, spec, seed=s) for name, spec in methods(variant, lam).items()}
        static_fair = [k for k in algs if k.startswith("Fair Louvain")][0]
        for b in batches:
            reps = {k: a.step(b) for k, a in algs.items()}
            ref = algs[static_fair].partition()
            nodes = sorted(ref, key=str)
            for k, a in algs.items():
                r = reps[k]
                mt = r.metrics
                for key in ("Q", "U", "F_ratio", "Q_div", "Q_min", "n_comms"):
                    agg[k][key].append(mt[key])
                if "Q_grdiv" in mt:
                    agg[k]["Q_grdiv"].append(mt["Q_grdiv"])
                agg[k]["seconds"].append(r.seconds)
                agg[k]["reset_frac"].append(r.dissolved_nodes / max(1, mt["n"]))
                agg[k]["restarts"].append(1.0 if r.restarted else 0.0)
                p = a.partition()
                agg[k]["NMI_vs_static_fair"].append(
                    nmi([ref[u] for u in nodes], [p[u] for u in nodes]))
                if not k.startswith(("Louvain", "Fair Louvain")):
                    for e, _ in r.level2:
                        events[k][e] += 1
                    events[k]["fair merges"] += r.fair_merges
                    events[k]["merges"] += r.merges
                    for e in r.lifecycle:
                        events[k]["life:" + e[0]] += 1
    return agg, events


def table(agg, keys):
    rows = ["| method | " + " | ".join(keys) + " |", "|---" * (len(keys) + 1) + "|"]
    for k, d in agg.items():
        rows.append(f"| {k} | " + " | ".join(f"{np.mean(d[x]):.4f}" for x in keys) + " |")
    return "\n".join(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=400)
    ap.add_argument("--k", type=int, default=16)
    ap.add_argument("--churn", type=float, default=0.002)
    ap.add_argument("--steps", type=int, default=8)
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--lam", type=float, default=1.0)
    ap.add_argument("--variants", default="fair,group,div")
    ap.add_argument("--multi", action="store_true", help="3 groups instead of 2")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    groups = ("a", "b", "c") if a.multi else (0, 1)
    out = [f"# Fair DynaMo prototype: n={a.n}, k={a.k}, churn={a.churn}, steps={a.steps}, seeds={a.seeds}, "
           f"lambda={a.lam}, groups={groups}\n",
           "Means over all snapshots and seeds. U = max_g Q_g - min_g Q_g, "
           "F_ratio = 1 - U/|Q|, reset_frac = share of vertices dissolved to singletons, "
           "NMI against static fair Louvain of the same variant.\n"]
    keys = ["Q", "U", "F_ratio", "Q_min", "Q_div", "n_comms", "seconds", "reset_frac",
            "restarts", "NMI_vs_static_fair"]
    for v in a.variants.split(","):
        agg, ev = run(a.n, a.steps, a.seeds, v, a.lam, groups, a.k, a.churn)
        k2 = keys + (["Q_grdiv"] if a.multi else [])
        out.append(f"\n## Variant: {v}\n\n" + table(agg, k2) + "\n")
        for k, c in ev.items():
            out.append(f"\n{k} events: " + ", ".join(f"{e}={n}" for e, n in sorted(c.items())))
        out.append("\n")
    text = "\n".join(out)
    print(text)
    if a.out:
        with open(a.out, "w") as f:
            f.write(text)


if __name__ == "__main__":
    main()
