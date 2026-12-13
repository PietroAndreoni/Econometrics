"""PRIM scenario discovery for the termination GSA (ema_workbench).

Called from termination_gsa_prim.R (R writes the inputs, reads the results):
    python -I prim_scenarios.py <dir> <target> [<target> ...]
<dir>/prim_x.csv: the inputs, one row per run (columns ending in "__cat" are
categorical; the suffix is dropped). <dir>/prim_y.csv: one 0/1 column per
target. For each target, writes into <dir>:
    prim_<target>_trajectory_<b>.csv  peeling trajectory of box b
    prim_<target>_boxes.csv           each selected box's restricted inputs:
                                      limits (numeric) or kept levels
                                      (categorical), quasi-p-value
    prim_<target>_summary.csv         coverage / density / mass of each box
Box selection on a trajectory: the highest-density box among those with
coverage >= COVERAGE_MIN (env PRIM_COVERAGE_MIN, default 0.5). Covering
(ema's default update): the next box is searched on the runs outside the
boxes already found, up to N_BOXES boxes, stopping when the next box's
density is below 1.2 x the remaining base rate. Pruning: from the selected
box, the restriction with the largest quasi-p-value is dropped until all are
below QP_MAX (summary: *_peeled before, the rest after pruning).
"""
import sys
import json
import numpy as np
import pandas as pd
from ema_workbench.analysis import prim
from ema_workbench import ema_logging

COVERAGE_MIN = float(__import__("os").environ.get("PRIM_COVERAGE_MIN", "0.5"))
QP_MAX = 0.05
N_BOXES = 3
PEEL_ALPHA = 0.05
MASS_MIN = 0.02


def read_inputs(d):
    x = pd.read_csv(f"{d}/prim_x.csv")
    for c in list(x.columns):
        if c.endswith("__cat"):
            x[c[:-5]] = x.pop(c).astype(str).astype("category")
    return x


def limits_table(box, i):
    """Restricted dimensions of box i with their quasi-p-values (the larger
    of the two sides restricted), one row per input."""
    lims, base, qp = box.box_lims[i], box.prim.box_init, box.qp[i]
    rows = []
    for col in qp:
        lo, hi = lims[col].iloc[0], lims[col].iloc[1]
        q = [v for v in qp[col] if v is not None and v >= 0]
        r = dict(input=col, qp=max(q) if q else np.nan)
        if isinstance(lo, (set, frozenset)):
            r.update(kind="categorical", low=np.nan, high=np.nan, levels="|".join(sorted(map(str, lo))),
                     n_levels=len(lo), n_levels_all=len(base[col].iloc[0]))
        else:
            r.update(kind="numeric", low=float(lo), high=float(hi), levels="",
                     low_restricted=bool(lo > base[col].iloc[0]), high_restricted=bool(hi < base[col].iloc[1]))
        rows.append(r)
    return pd.DataFrame(rows)


def select_point(box, n_cases):
    """Highest density with coverage of the remaining cases >= COVERAGE_MIN
    (ema's coverage is of all cases, which later boxes cannot reach); None if
    no box qualifies."""
    t = box.peeling_trajectory
    ok = t[t["k"] / n_cases >= COVERAGE_MIN]
    return int(ok["density"].idxmax()) if len(ok) else None


def run_target(d, x, y, name):
    n_all = int(y.sum())
    p = prim.Prim(x, y, threshold=0.5, peel_alpha=PEEL_ALPHA, mass_min=MASS_MIN)
    out_boxes, out_summary = [], []
    for b in range(1, N_BOXES + 1):
        box = p.find_box()  # updates yi_remaining (covering)
        if box is None or y[p.yi_remaining].sum() < 20:
            break
        base = float(y[p.yi_remaining].mean())
        box.peeling_trajectory.to_csv(f"{d}/prim_{name}_trajectory_{b}.csv", index=False)
        n_cases = int(y[p.yi_remaining].sum())
        i = select_point(box, n_cases)
        if i is None:
            break
        row = box.peeling_trajectory.iloc[i]
        if b > 1 and row["density"] < 1.2 * base:
            break
        box.select(i)
        peeled = dict(point=i, coverage_peeled=float(row["k"]) / n_cases, density_peeled=float(row["density"]),
                      res_dim_peeled=int(row["res_dim"]))
        # Pruning: drop the restriction with the largest quasi-p-value until
        # all are below QP_MAX (each drop appends a box to the trajectory).
        while True:
            lt = limits_table(box, box._cur_box)
            if not len(lt) or lt["qp"].max() < QP_MAX:
                break
            box.drop_restriction(lt.loc[lt["qp"].idxmax(), "input"], i=box._cur_box)
        j = box._cur_box
        row = box.peeling_trajectory.iloc[j]
        if b > 1 and row["density"] < 1.2 * base:
            break
        lt.insert(0, "box", b)
        out_boxes.append(lt)
        n_hit = int(y[box.yi].sum())
        out_summary.append(dict(box=b, **peeled, n_box=len(box.yi), n_cases_box=n_hit,
                                coverage_step=float(row["k"]) / n_cases, density=float(row["density"]),
                                mass_step=float(row["mass"]), coverage_total=n_hit / n_all,
                                mass_total=len(box.yi) / len(y), base_rate_step=base,
                                res_dim=int(row["res_dim"])))
    pd.concat(out_boxes).to_csv(f"{d}/prim_{name}_boxes.csv", index=False)
    pd.DataFrame(out_summary).to_csv(f"{d}/prim_{name}_summary.csv", index=False)


def main():
    ema_logging.log_to_stderr(__import__("logging").WARNING)
    d, targets = sys.argv[1], sys.argv[2:]
    x = read_inputs(d)
    yy = pd.read_csv(f"{d}/prim_y.csv")
    for t in targets:
        y = yy[t].to_numpy()
        m = ~np.isnan(y)
        run_target(d, x[m].reset_index(drop=True), y[m].astype(int), t)
        print(json.dumps(dict(target=t, n=int(m.sum()), cases=int(y[m].sum()))))


if __name__ == "__main__":
    main()
