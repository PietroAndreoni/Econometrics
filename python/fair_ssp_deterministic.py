"""The 7 SSP scenarios of data/fair_ssp_zenodo7838148 rerun with FaIR internal
variability switched off (stochastic_run = False): each of the 1,001 members'
forced response only, 1750-2301. Same setup otherwise (fair_setup.build_fair),
same variables, layout and member order as the Zenodo files, so the GSA reads
them unchanged. Natural variability is then the ERA5 noise paths alone.

Usage (from the project root):
  conda.exe run -n rff-fair python -I python/fair_ssp_deterministic.py <project_root>
Writes data/fair_ssp_deterministic/<scenario>.nc (never overwrites) and
data/fair_ssp_deterministic/check.csv (noise of the old vs the new members).
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(ROOT / "python"))
from fair_setup import build_fair, read_configs, rebased_temperature  # noqa: E402

DATAIN = ROOT / "data" / "fair_calibration"
LOCAL = ROOT / "data" / "fair_ssp_zenodo7838148"
OUT = ROOT / "data" / "fair_ssp_deterministic"
OUT.mkdir(parents=True, exist_ok=True)
SCENARIOS = ["ssp119", "ssp126", "ssp245", "ssp370", "ssp434", "ssp460", "ssp585"]


def detrended_sd(t, years, lo=2025, hi=2100):
    """Median over members of the SD of year-to-year differences (a trend-free noise measure)."""
    k = (years >= lo) & (years <= hi)
    return float(np.median(np.std(np.diff(t[k, :], axis=0), axis=0)))


configs = np.array(list(read_configs(DATAIN).index))
rows = []
for scen in SCENARIOS:
    path = OUT / f"{scen}.nc"
    local = xr.open_dataset(LOCAL / f"{scen}.nc")
    years = local["year"].values
    if path.exists():
        print(f"{scen}: exists, skipped", flush=True)
        new = xr.open_dataset(path)
    else:
        t0 = time.time()
        f = build_fair(scen, DATAIN, stochastic=False)
        f.run(progress=False)
        temp = rebased_temperature(f).astype(np.float32)
        erf = f.forcing_sum[:, 0, :].data.astype(np.float32)
        conc = {g: f.concentration[:, 0, :, f.species.index(g)].data.astype(np.float32) for g in ["CO2", "CH4"]}
        ds = xr.Dataset(
            {"temperature": (("year", "run"), temp),
             "effective_radiative_forcing": (("year", "run"), erf),
             "co2_concentration": (("year", "run"), conc["CO2"]),
             "ch4_concentration": (("year", "run"), conc["CH4"])},
            coords={"year": years, "run": configs.astype(np.int32)},
            attrs={"description": "FaIR 2.1.0, calibration v1.0 (1,001 members), stochastic_run=False; "
                                  "temperature above 1850-1900 (as data/fair_ssp_zenodo7838148)",
                   "script": "python/fair_ssp_deterministic.py"})
        ds.to_netcdf(path)
        del f
        print(f"{scen}: {time.time() - t0:.0f} s", flush=True)
        new = xr.open_dataset(path)
    assert np.array_equal(new["run"].values, local["run"].values), "member order differs"
    t_old = local["temperature"].transpose("year", "run").values
    t_new = new["temperature"].transpose("year", "run").values
    e_old = local["effective_radiative_forcing"].transpose("year", "run").values
    e_new = new["effective_radiative_forcing"].transpose("year", "run").values
    for y in [2050, 2100, 2200, 2300]:
        i = int(np.where(years == y)[0][0])
        rows.append({"scenario": scen, "year": y,
                     "old_p05": np.quantile(t_old[i], .05), "old_p50": np.median(t_old[i]), "old_p95": np.quantile(t_old[i], .95),
                     "new_p05": np.quantile(t_new[i], .05), "new_p50": np.median(t_new[i]), "new_p95": np.quantile(t_new[i], .95),
                     "median_member_diff": float(np.median(t_new[i] - t_old[i])),
                     "erf_median_member_diff": float(np.median(e_new[i] - e_old[i])),
                     "old_dT_sd_2025_2100": detrended_sd(t_old, years), "new_dT_sd_2025_2100": detrended_sd(t_new, years)})
    local.close()
    new.close()

rep = pd.DataFrame(rows)
rep.to_csv(OUT / "check.csv", index=False)
print(rep.round(3).to_string(index=False))
