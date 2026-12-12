import numpy as np
import pandas as pd

Length = 20e-6
Rc = 0.5e-6
Na = 6.0223e23
Volume = np.pi * Rc**2 * Length
k_agg1 = -55.0

phi_entire_list = [2000.0, 3000.0, 4000.0, 5000.0, 6000.0, 7000.0, 8000.0]
phitot_list = []
energy_list = []
conc_list = []
for pe in phi_entire_list:
    conc = 1e3 * pe / (Volume * Na)
    conc_list.append(conc)
    df = pd.read_csv("./Ws_" + str(pe) + ".csv")
    df = df[df["Agg. coeff."] == k_agg1]
    phitot_list.append(list(df["Phitot"])[0])
    energy_list.append(list(df["Energy"])[0])
df_save = pd.DataFrame()
df_save["phitot"] = phitot_list
df_save["energy"] = energy_list
df_save["conc"] = conc_list
df_save["phi_entire"] = phi_entire_list
df_save.to_csv("minData" + "_" + str(k_agg1) + ".csv")    
    
