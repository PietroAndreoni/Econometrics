"""Check 1: reproduce the local FaIR SSP runs (data/fair_ssp_zenodo7838148) with
fair 2.1.0 + calibration v1.0, and extract each member's ECS, TCR and timescales.

Usage (from the project root):
  python -I python/fair_reproduce_ssp.py <project_root>
Writes results/rff_fair_diagnostic/ssp_reproduction.csv, member_parameters.csv.
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(ROOT / "python"))
from fair_setup import build_fair, member_parameters, read_configs, rebased_temperature  # noqa: E402

DATAIN = ROOT / "data" / "fair_calibration"
LOCAL = ROOT / "data" / "fair_ssp_zenodo7838148"
OUT = ROOT / "results" / "rff_fair_diagnostic"
OUT.mkdir(parents=True, exist_ok=True)
YEARS = [2050, 2100, 2200, 2300]

rows = []
for scen in ["ssp245", "ssp585"]:
    t0 = time.time()
    f = build_fair(scen, DATAIN)
    f.run(progress=False)
    temp = rebased_temperature(f)  # (552 years x members)
    runtime = time.time() - t0
    local = xr.open_dataset(LOCAL / f"{scen}.nc")
    lt = local["temperature"].transpose("year", "run").values
    same_order = np.array_equal(local["run"].values, np.array(read_configs(DATAIN).index))
    for y in YEARS:
        i = y - 1750
        a, b = temp[i, :], lt[i, :]
        qa, qb = np.quantile(a, [0.05, 0.5, 0.95]), np.quantile(b, [0.05, 0.5, 0.95])
        rows.append({"scenario": scen, "year": y, "rerun_p05": qa[0], "rerun_p50": qa[1], "rerun_p95": qa[2],
                     "local_p05": qb[0], "local_p50": qb[1], "local_p95": qb[2],
                     "max_abs_member_diff": float(np.max(np.abs(a - b))), "same_member_order": same_order,
                     "runtime_s": runtime})
    local.close()
    del f
    print(f"{scen}: {runtime:.0f} s", flush=True)

rep = pd.DataFrame(rows)
rep.to_csv(OUT / "ssp_reproduction.csv", index=False)
print(rep.round(3).to_string(index=False))

mp = member_parameters(DATAIN)
mp.to_csv(OUT / "member_parameters.csv", index=False)
print(mp.describe().round(3).to_string())
