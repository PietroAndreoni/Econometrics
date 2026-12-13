"""FaIR warming paths of the RFF termination GSA, one per run: each run is one
FaIR config with its own calibrated member (parameters of that member) and its
own RFF-SP draw (emissions), internal variability off (stochastic_run=False).
FaIR's emissions carry a config dimension, so all the runs of a batch go in one
call (cost about that of as many members).

Emissions as python/rff_fair_diagnostic.py (GIVE / EPA 2023 style): RFF CO2
(GtC -> GtCO2; land use = SSP2-4.5's CO2 AFOLU, fossil = the rest), CH4 (Mt) and
N2O (Mt N2 -> Mt N2O); every other species SSP2-4.5 (RCMIP); before 2020 the
SSP2-4.5 history, from 2020 the RFF series plus the 2020 gap to SSP2-4.5 fading
linearly to zero by 2050.

Usage: python -I python/fair_rff_runs.py <project_root> <runs.csv> <out.nc> [batch]
  runs.csv: id, member (1-based position in the calibration), rff (RFF sample).
  out.nc: temperature (year 1750-2301 x id) above 1850-1900, float32.
Also writes, once, data/fair_calibration/member_timescales.csv: each member's
three EBM timescales and response weights, and its effective rebound time
tau_eff (years): the e-folding time of the fast + middle response,
w1 (1 - exp(-t / tau1)) + w2 (1 - exp(-t / tau2)) = (1 - 1/e) (w1 + w2).
"""

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

ROOT = Path(sys.argv[1]).resolve()
RUNS = Path(sys.argv[2])
OUT = Path(sys.argv[3])
BATCH = int(sys.argv[4]) if len(sys.argv) > 4 else 512
sys.path.insert(0, str(ROOT / "python"))
from fair_setup import build_fair, read_configs, rebased_temperature  # noqa: E402

DATAIN = ROOT / "data" / "fair_calibration"
RFF = ROOT / "data" / "rff_sp" / "emissions"
CONV = {"co2": 44.009 / 12.011, "ch4": 1.0, "n2o": 44.013 / 28.013}


def member_timescales():
    path = DATAIN / "member_timescales.csv"
    if path.exists():
        return
    from fair.energy_balance_model import EnergyBalanceModel
    rows = []
    for pos, (config, p) in enumerate(read_configs(DATAIN).iterrows(), start=1):
        e = EnergyBalanceModel(ocean_heat_capacity=p[["c1", "c2", "c3"]].values.astype(float),
                               ocean_heat_transfer=p[["kappa1", "kappa2", "kappa3"]].values.astype(float),
                               deep_ocean_efficacy=float(p["epsilon"]), gamma_autocorrelation=float(p["gamma"]),
                               forcing_4co2=float(p["F_4xCO2"]), stochastic_run=False)
        e.emergent_parameters()
        tau = np.asarray(e.timescales, float)
        a = np.asarray(e.response_coefficients, float)
        o = np.argsort(tau)
        tau, a = tau[o], a[o]
        w = a / a.sum()
        target = (1 - np.exp(-1)) * (w[0] + w[1])
        lo, hi = 0.0, 500.0
        for _ in range(80):
            m = (lo + hi) / 2
            v = w[0] * (1 - np.exp(-m / tau[0])) + w[1] * (1 - np.exp(-m / tau[1]))
            lo, hi = (m, hi) if v < target else (lo, m)
        rows.append({"member": pos, "config": config, "tau1": tau[0], "tau2": tau[1], "tau3": tau[2],
                     "w1": w[0], "w2": w[1], "w3": w[2], "tau_eff": (lo + hi) / 2})
    pd.DataFrame(rows).to_csv(path, index=False)
    print("wrote", path, flush=True)


def run_batch(part, em):
    f = build_fair("ssp245", DATAIN, stochastic=False, members=part["member"].values - 1)
    years = np.floor(f.timepoints).astype(int)
    E = f.emissions
    afolu = E.loc[dict(specie="CO2 AFOLU")].values[:, 0, 0]
    base = {"co2": E.loc[dict(specie="CO2 FFI")].values[:, 0, 0] + afolu,
            "ch4": E.loc[dict(specie="CH4")].values[:, 0, 0],
            "n2o": E.loc[dict(specie="N2O")].values[:, 0, 0]}
    i20 = int(np.where(years == 2020)[0][0])
    fade = np.clip((2050 - years) / (2050 - 2020), 0, 1)
    after = years >= 2020
    new = {}
    for g in ["co2", "ch4", "n2o"]:
        rff = em[g].reindex(index=years, columns=part["rff"].values).values * CONV[g]  # years x runs, NaN < 2020
        series = np.repeat(base[g][:, None], len(part), axis=1)
        gap = base[g][i20] - rff[i20, :]
        series[after, :] = rff[after, :] + gap[None, :] * fade[after, None]
        new[g] = series
    E.loc[dict(specie="CO2 FFI")] = (new["co2"] - afolu[:, None])[:, None, :]
    E.loc[dict(specie="CH4")] = new["ch4"][:, None, :]
    E.loc[dict(specie="N2O")] = new["n2o"][:, None, :]
    f.run(progress=False)
    return rebased_temperature(f).astype(np.float32)  # years x runs


member_timescales()
runs = pd.read_csv(RUNS)
em = {g: pd.read_csv(RFF / f"rffsp_{g}_emissions.csv").pivot(index="year", columns="sample", values="value")
      for g in ["co2", "ch4", "n2o"]}
t0 = time.time()
out = []
for start in range(0, len(runs), BATCH):
    part = runs.iloc[start:start + BATCH]
    if len(part) == 1:  # FaIR squeezes a single config: run it twice
        part = pd.concat([part, part])
        out.append(run_batch(part, em)[:, :1])
    else:
        out.append(run_batch(part, em))
    print(f"runs {start + 1}-{start + len(part)}: {time.time() - t0:.0f} s", flush=True)
temp = np.concatenate(out, axis=1)
xr.Dataset({"temperature": (("year", "id"), temp)},
           coords={"year": np.arange(1750, 2302), "id": runs["id"].values.astype(np.int32)},
           attrs={"description": "FaIR 2.1.0, calibration v1.0, stochastic_run=False; one config per GSA run "
                                 "(member, RFF-SP draw); temperature above 1850-1900",
                  "script": "python/fair_rff_runs.py"}).to_netcdf(OUT)
print(f"wrote {OUT}: {temp.shape[1]} runs, {time.time() - t0:.0f} s", flush=True)
