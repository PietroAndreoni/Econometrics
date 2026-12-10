"""Diagnostic: RFF-SP emissions through FaIR v2.1.0 (calibration v1.0, 1,001 members,
stochastic as the reference runs), to 2300, for ~10 RFF draws spread over the
distribution of cumulative CO2 emissions 2020-2300.

Emissions (GIVE / EPA 2023 style): RFF CO2 (total, GtC/yr -> GtCO2/yr), CH4 (Mt
CH4/yr) and N2O (Mt N2/yr -> Mt N2O/yr, x 44/28); every other species from
SSP2-4.5 (RCMIP). The RFF total CO2 is split as land use = SSP2-4.5's CO2 AFOLU
and fossil = RFF total less that. Before 2020 the SSP2-4.5 history; from 2020 on
the RFF series plus the 2020 gap to SSP2-4.5 fading linearly to zero by 2050
(harmonisation at the join year).

Cross-check: the same draws as run by Smith (Zenodo 10.5281/zenodo.7838148,
output?.zip, run?????.nc; other species infilled with Silicone instead of
SSP2-4.5), fetched one file at a time with remotezip.

Usage: python -I python/rff_fair_diagnostic.py <project_root> [n_draws]
Writes results/rff_fair_diagnostic/: rff_draws_warming.csv (per draw: warming
2100/2200/2300, median and 5-95% over members, ours and Smith's), runtime.txt,
temperature_rff_<sample>.nc (ours, years x members).
"""

import sys
import time
import tracemalloc
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(sys.argv[1]).resolve()
N_DRAWS = int(sys.argv[2]) if len(sys.argv) > 2 else 10
sys.path.insert(0, str(ROOT / "python"))
from fair_setup import build_fair, rebased_temperature  # noqa: E402

DATAIN = ROOT / "data" / "fair_calibration"
RFF = ROOT / "data" / "rff_sp" / "emissions"
OUT = ROOT / "results" / "rff_fair_diagnostic"
SMITH = OUT / "smith_runs"
OUT.mkdir(parents=True, exist_ok=True)
SMITH.mkdir(parents=True, exist_ok=True)
YEARS = [2050, 2100, 2200, 2300]

em = {g: pd.read_csv(RFF / f"rffsp_{g}_emissions.csv").pivot(index="year", columns="sample", values="value")
      for g in ["co2", "ch4", "n2o"]}
cum = em["co2"].sum(axis=0)
qs = (np.arange(N_DRAWS) + 0.5) / N_DRAWS
draws = [int((cum - cum.quantile(q)).abs().idxmin()) for q in qs]
print("draws:", draws, "cumulative CO2 2020-2300 (GtC):", [round(float(cum[d])) for d in draws], flush=True)

CONV = {"co2": 44.009 / 12.011, "ch4": 1.0, "n2o": 44.013 / 28.013}
rows = []
tracemalloc.start()
t_all = time.time()
for d in draws:
    t0 = time.time()
    f = build_fair("ssp245", DATAIN)
    tp = f.timepoints  # 1750.5 ... 2300.5
    years = np.floor(tp).astype(int)
    E = f.emissions
    afolu = E.loc[dict(specie="CO2 AFOLU")].values[:, 0, 0]
    base = {"co2": E.loc[dict(specie="CO2 FFI")].values[:, 0, 0] + afolu,
            "ch4": E.loc[dict(specie="CH4")].values[:, 0, 0],
            "n2o": E.loc[dict(specie="N2O")].values[:, 0, 0]}
    new = {}
    for g in ["co2", "ch4", "n2o"]:
        rff = em[g][d].reindex(years).values * CONV[g]  # NaN before 2020
        i20 = np.where(years == 2020)[0][0]
        gap = base[g][i20] - rff[i20]
        fade = np.clip((2050 - years) / (2050 - 2020), 0, 1)
        series = base[g].copy()
        after = years >= 2020
        series[after] = rff[after] + gap * fade[after]
        new[g] = series
        if d == draws[0]:
            print(f"{g}: SSP2-4.5 2020 {base[g][i20]:.3f}, RFF 2020 {rff[i20]:.3f} (gap {gap:.3f})", flush=True)
    E.loc[dict(specie="CO2 FFI")] = (new["co2"] - afolu)[:, None, None]
    E.loc[dict(specie="CH4")] = new["ch4"][:, None, None]
    E.loc[dict(specie="N2O")] = new["n2o"][:, None, None]
    f.run(progress=False)
    temp = rebased_temperature(f)  # 552 x 1001
    run_s = time.time() - t0
    xr.Dataset({"temperature": (["year", "run"], temp.astype("float32"))},
               coords={"year": np.arange(1750, 2302), "run": f.configs}).to_netcdf(OUT / f"temperature_rff_{d:05d}.nc")
    # Smith's run of the same draw.
    smith = None
    try:
        from remotezip import RemoteZip
        zipno = (d - 1) // 1000
        local = SMITH / f"run{d:05d}.nc"
        if not local.exists():
            with RemoteZip(f"https://zenodo.org/records/7838148/files/output{zipno}.zip") as z:
                with z.open(f"data_output/stochastic/run{d:05d}.nc") as src:
                    local.write_bytes(src.read())
        ds = xr.open_dataset(local)
        smith = ds["temperature"].transpose("year", "run").values
        ds.close()
    except Exception as e:  # noqa: BLE001
        print("Smith run not available:", e, flush=True)
    for y in YEARS:
        i = y - 1750
        r = {"sample": d, "cum_co2_GtC": float(cum[d]), "year": y,
             **{f"ours_p{int(q*100):02d}": np.quantile(temp[i], q) for q in [0.05, 0.5, 0.95]}, "runtime_s": run_s}
        if smith is not None:
            j = y - 2020  # Smith's files hold 2020-2301
            r.update({f"smith_p{int(q*100):02d}": np.quantile(smith[j], q) for q in [0.05, 0.5, 0.95]})
            r["median_abs_member_diff"] = float(np.median(np.abs(temp[i] - smith[j])))
        rows.append(r)
    del f
    print(f"draw {d}: {run_s:.0f} s; 2100 median {np.median(temp[350]):.2f} C", flush=True)

cur, peak = tracemalloc.get_traced_memory()
res = pd.DataFrame(rows)
res.to_csv(OUT / "rff_draws_warming.csv", index=False)
(OUT / "runtime.txt").write_text(f"{len(draws)} draws x 1001 members, 1750-2301: {time.time() - t_all:.0f} s; "
                                 f"python peak traced memory {peak / 1e9:.2f} GB\n")
print(res.round(2).to_string(index=False))
print((OUT / "runtime.txt").read_text())
