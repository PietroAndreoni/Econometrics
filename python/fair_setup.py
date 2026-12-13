"""FaIR v2.1.0 set up as in the reference runs of Zenodo 10.5281/zenodo.7838148
(chrisroadmap/rff-fair2.1, scripts/09_run-ssp-scenarios.py): the AR6 calibration
v1.0 (Zenodo 7545157, 1,001 constrained members), solar and volcanic forcing of
fair-calibrate v1.0, emissions from RCMIP, stochastic internal variability with
each member's seed.

build_fair(scenario, datain) returns a FAIR instance allocated, filled and ready
to run for one RCMIP scenario (emissions can be overwritten before f.run()).
member_parameters(datain) returns each member's ECS, TCR and the timescales of
its three-layer energy balance model.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from fair import FAIR
from fair.energy_balance_model import EnergyBalanceModel
from fair.interface import fill, initialise
from fair.io import read_properties

MINOR_GHG = [
    "CFC-11", "CFC-12", "CFC-113", "CFC-114", "CFC-115", "HCFC-22", "HCFC-141b",
    "HCFC-142b", "CCl4", "CHCl3", "CH2Cl2", "CH3Cl", "CH3CCl3", "CH3Br",
    "Halon-1211", "Halon-1301", "Halon-2402", "CF4", "C2F6", "C3F8", "c-C4F8",
    "C4F10", "C5F12", "C6F14", "C7F16", "C8F18", "NF3", "SF6", "SO2F2", "HFC-125",
    "HFC-134a", "HFC-143a", "HFC-152a", "HFC-227ea", "HFC-23", "HFC-236fa",
    "HFC-245fa", "HFC-32", "HFC-365mfc", "HFC-4310mee",
]


def read_configs(datain):
    return pd.read_csv(Path(datain) / "calibrated_constrained_parameters.csv", index_col=0)


def natural_forcing(datain):
    df_solar = pd.read_csv(Path(datain) / "solar_erf_timebounds.csv", index_col="year")
    df_volcanic = pd.read_csv(Path(datain) / "volcanic_ERF_monthly_-950001-201912.csv")
    solar = np.zeros(552)
    volcanic = np.zeros(552)
    trend_shape = np.ones(552)
    trend_shape[:271] = np.linspace(0, 1, 271)
    for i, year in enumerate(np.arange(1750, 2021)):
        volcanic[i] = np.mean(df_volcanic.loc[((year - 1) <= df_volcanic["year"]) & (df_volcanic["year"] < year)].erf)
    volcanic[271:281] = np.linspace(1, 0, 10) * volcanic[270]
    solar[:551] = df_solar["erf"].loc[1750:2300].values
    return solar, volcanic, trend_shape


def build_fair(scenario, datain, stochastic=True, members=None):
    """stochastic=False switches off internal variability (sigma_eta, sigma_xi):
    each member's forced response only."""
    df_configs = read_configs(datain)
    if members is not None:
        # One config per entry: the calibrated member at that position (0-based),
        # repeated as needed (e.g. one config per GSA run), labelled 0..n-1.
        df_configs = df_configs.iloc[np.asarray(members, dtype=int)]
        configs = np.arange(len(df_configs))
    else:
        configs = np.array(list(df_configs.index))
    solar, volcanic, trend_shape = natural_forcing(datain)

    f = FAIR(ch4_method="Thornhill2021")
    f.define_time(1750, 2301, 1)
    f.define_scenarios([scenario])
    f.define_configs(configs)
    species, properties = read_properties()
    f.define_species(species, properties)
    f.allocate()
    f.fill_from_rcmip()

    fill(f.forcing, volcanic[:, None, None] * df_configs["scale Volcanic"].values.squeeze(), specie="Volcanic")
    fill(f.forcing, solar[:, None, None] * df_configs["solar_amplitude"].values.squeeze()
         + trend_shape[:, None, None] * df_configs["solar_trend"].values.squeeze(), specie="Solar")

    fill(f.climate_configs["ocean_heat_capacity"], df_configs.loc[:, "c1":"c3"].values)
    fill(f.climate_configs["ocean_heat_transfer"], df_configs.loc[:, "kappa1":"kappa3"].values)
    fill(f.climate_configs["deep_ocean_efficacy"], df_configs["epsilon"].values.squeeze())
    fill(f.climate_configs["gamma_autocorrelation"], df_configs["gamma"].values.squeeze())
    fill(f.climate_configs["sigma_eta"], df_configs["sigma_eta"].values.squeeze())
    fill(f.climate_configs["sigma_xi"], df_configs["sigma_xi"].values.squeeze())
    fill(f.climate_configs["seed"], df_configs["seed"].values)
    fill(f.climate_configs["stochastic_run"], bool(stochastic))
    fill(f.climate_configs["use_seed"], True)
    fill(f.climate_configs["forcing_4co2"], df_configs["F_4xCO2"].values)

    f.fill_species_configs()
    fill(f.species_configs["iirf_0"], df_configs["r0"].values.squeeze(), specie="CO2")
    fill(f.species_configs["iirf_airborne"], df_configs["rA"].values.squeeze(), specie="CO2")
    fill(f.species_configs["iirf_uptake"], df_configs["rU"].values.squeeze(), specie="CO2")
    fill(f.species_configs["iirf_temperature"], df_configs["rT"].values.squeeze(), specie="CO2")
    fill(f.species_configs["aci_scale"], df_configs["beta"].values.squeeze())
    for sp, col in [("Sulfur", "shape Sulfur"), ("BC", "shape BC"), ("OC", "shape OC")]:
        fill(f.species_configs["aci_shape"], df_configs[col].values.squeeze(), specie=sp)
    fill(f.species_configs["unperturbed_lifetime"], 10.11702748, specie="CH4")
    fill(f.species_configs["baseline_emissions"], 19.019783117809567, specie="CH4")
    fill(f.species_configs["baseline_emissions"], 0.08602230754, specie="N2O")
    for sp in ["BC", "CH4", "N2O", "NH3", "NOx", "OC", "Sulfur", "VOC",
               "Equivalent effective stratospheric chlorine"]:
        fill(f.species_configs["erfari_radiative_efficiency"], df_configs[f"ari {sp}"].values, specie=sp)
    for sp in ["CO2", "CH4", "N2O", "Stratospheric water vapour", "Contrails",
               "Light absorbing particles on snow and ice", "Land use"]:
        fill(f.species_configs["forcing_scale"], df_configs[f"scale {sp}"].values.squeeze(), specie=sp)
    for sp in MINOR_GHG:
        fill(f.species_configs["forcing_scale"], df_configs["scale minorGHG"].values.squeeze(), specie=sp)
    for sp in ["CH4", "N2O", "Equivalent effective stratospheric chlorine", "CO", "VOC", "NOx"]:
        fill(f.species_configs["ozone_radiative_efficiency"], df_configs[f"o3 {sp}"].values, specie=sp)
    fill(f.species_configs["forcing_efficacy"], 0.6, specie="Volcanic")
    fill(f.species_configs["baseline_concentration"], df_configs["co2_concentration_1750"].values.squeeze(),
         specie="CO2")

    initialise(f.concentration, f.species_configs["baseline_concentration"])
    initialise(f.forcing, 0)
    initialise(f.temperature, 0)
    initialise(f.cumulative_emissions, 0)
    initialise(f.airborne_emissions, 0)
    return f


def rebased_temperature(f):
    """Surface temperature (years x members) rebased to 1850-1900, as the reference output."""
    t = f.temperature[:, 0, :, 0].data
    w = np.ones(52)
    w[0] = w[-1] = 0.5
    return t - np.average(t[100:152, :], weights=w, axis=0)


def member_parameters(datain):
    """ECS, TCR and the three EBM timescales of each member (deterministic EBM)."""
    df = read_configs(datain)
    rows = []
    for config, p in df.iterrows():
        ebm = EnergyBalanceModel(
            ocean_heat_capacity=p[["c1", "c2", "c3"]].values.astype(float),
            ocean_heat_transfer=p[["kappa1", "kappa2", "kappa3"]].values.astype(float),
            deep_ocean_efficacy=float(p["epsilon"]),
            gamma_autocorrelation=float(p["gamma"]),
            forcing_4co2=float(p["F_4xCO2"]),
            stochastic_run=False,
        )
        ebm.emergent_parameters()
        tau = np.sort(np.asarray(ebm.timescales, dtype=float))
        rows.append({"config": config, "ecs": float(ebm.ecs), "tcr": float(ebm.tcr),
                     "tau_fast": tau[0], "tau_mid": tau[1], "tau_slow": tau[2]})
    return pd.DataFrame(rows)
