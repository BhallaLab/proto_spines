import pandas as pd
import numpy as np



def extract_data(mu0, k_agg1, N, conc):
    df = pd.read_csv("./analytical_refined/N" + str(N) + "_" + "probability_" + str(k_agg1) + "_" + str(conc) + ".csv")
    try:
       min_energy = float(df[df["highEnergy"] == np.nanmin(df["highEnergy"])]["highEnergy"])
       HRM = float(df[df["highEnergy"] == np.nanmin(df["highEnergy"])]["HRM"])
       HTHETA = float(df[df["highEnergy"] == np.nanmin(df["highEnergy"])]["HTHETA"])
       HRP = float(df[df["highEnergy"] == np.nanmin(df["highEnergy"])]["HRP"])
       LRM = float(df[df["lowEnergy"] == np.nanmin(df["lowEnergy"])]["LRM"])
       LTHETA = float(df[df["lowEnergy"] == np.nanmin(df["lowEnergy"])]["LTHETA"])
       LRP = float(df[df["lowEnergy"] == np.nanmin(df["lowEnergy"])]["LRP"])
    except:
       print("No minimum energy at: ", N, conc)
       min_energy = np.nan
       HRM = np.nan
       HTHETA = np.nan
       HRP = np.nan
       LRM = np.nan
       LTHETA = np.nan
       LRP = np.nan
       sum_energy = np.nan
    if min_energy == df.iloc[0]["highEnergy"]:
       min_energy = np.nan
       sum_energy = np.nan
    else:
       sum_energy = N * min_energy 
    return sum_energy, HRM, HTHETA, HRP, LRM, LTHETA, LRP
 
