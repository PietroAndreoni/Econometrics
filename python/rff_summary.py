"""Summaries of the RFF-SPs (data/rff_sp): emissions (CO2, CH4, N2O) and country
GDP per capita / population (pop_income/*.feather, a subsample of draws).

Usage: python -I python/rff_summary.py <project_root> [n_income_draws]
Writes results/rff_fair_diagnostic/rff_emissions_summary.csv, rff_income_summary.csv.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(sys.argv[1]).resolve()
N_INC = int(sys.argv[2]) if len(sys.argv) > 2 else 500
RFF = ROOT / "data" / "rff_sp"
OUT = ROOT / "results" / "rff_fair_diagnostic"
OUT.mkdir(parents=True, exist_ok=True)
Q = [0.05, 0.25, 0.5, 0.75, 0.95]

rows = []
for gas in ["co2", "ch4", "n2o"]:
    d = pd.read_csv(RFF / "emissions" / f"rffsp_{gas}_emissions.csv")
    if gas == "co2":
        years = np.sort(d.year.unique())
        print(f"emissions: {d['sample'].nunique()} draws, years {years.min()}-{years.max()} "
              f"(step {np.unique(np.diff(years))})")
    for y in [2020, 2050, 2100, 2150, 2200, 2300]:
        v = d.loc[d.year == y, "value"]
        rows.append({"gas": gas, "year": y, "n": len(v), **{f"p{int(q*100):02d}": v.quantile(q) for q in Q},
                     "mean": v.mean()})
em = pd.DataFrame(rows)
em.to_csv(OUT / "rff_emissions_summary.csv", index=False)
print(em.round(3).to_string(index=False))

# Country GDP per capita and population: a random subsample of draws.
files = sorted((RFF / "pop_income").glob("*.feather"))
print(f"pop_income: {len(files)} files")
ex = pd.read_feather(files[0])
print("columns:", list(ex.columns), "| rows:", len(ex), "| countries:", ex.iloc[:, 0].nunique() if ex.shape[1] else None)
print(ex.head(3).to_string())
rng = np.random.default_rng(20261209)
pick = rng.choice(len(files), size=min(N_INC, len(files)), replace=False)
stats = []
for k in pick:
    d = pd.read_feather(files[k])
    cols = {c.lower(): c for c in d.columns}
    year, country = cols.get("year"), cols.get("country") or cols.get("iso3")
    gdp, pop = cols.get("gdp"), cols.get("pop")
    w = d.groupby(year)[[gdp, pop]].sum()
    ypc = w[gdp] / w[pop]
    def g(a, b):
        return (ypc.loc[b] / ypc.loc[a]) ** (1 / (b - a)) - 1
    stats.append({"file": files[k].name, "countries": d[country].nunique(), "years": f"{d[year].min()}-{d[year].max()}",
                  "pop_2100_bn": w.loc[2100, pop] / 1e6 if 2100 in w.index else np.nan,
                  "pop_2300_bn": w.loc[2300, pop] / 1e6 if 2300 in w.index else np.nan,
                  "g_2020_2100": g(2020, 2100), "g_2100_2200": g(2100, 2200), "g_2200_2300": g(2200, 2300)})
inc = pd.DataFrame(stats)
inc.to_csv(OUT / "rff_income_summary.csv", index=False)
print(inc[["countries", "years"]].drop_duplicates().to_string(index=False))
print(inc[["pop_2100_bn", "pop_2300_bn", "g_2020_2100", "g_2100_2200", "g_2200_2300"]].quantile(Q).round(4).to_string())
