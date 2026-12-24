import numpy as np
import matplotlib.pyplot as plt
from scipy import optimize
import totalEnergy as TE
import pandas as pd
import seaborn as sns
import random
from functools import partial
from multiprocessing import Pool
from scipy.optimize import LinearConstraint, NonlinearConstraint

search_tolerance = 100e-9
phi_entire = TE.phi_entire
V_cyt = TE.V_cyt
phisat = TE.phisat
Kb = 40.0
diffL = TE.diffL
tot_num_voxels = int(TE.Length * 1e-6 / diffL)
param_list = []
#mu0_space = [-1.0, -2.0, -3.0, -3.5, -4.0, -4.5, -5.0, -6.0]
df_non_refined = pd.read_csv("./Ws_" + str(TE.phi_entire) + ".csv")
for i in range(len(df_non_refined)):
    if df_non_refined.iloc[i]["Speed"] < search_tolerance * 1e9 and df_non_refined.iloc[i]["Phitot"] > 500.0:
        param_list.append([df_non_refined.iloc[i]["mu0"], df_non_refined.iloc[i]["Agg. coeff."]])
print(param_list)
#k_agg_list = [-4.0, -8.0, -12.0, -16.0, -20.0]
n_opt_it = 40
refinement = 1

linear_constraint1 = LinearConstraint( [[1, 0, 0]], [0.001], [5.0] )
linear_constraint2 = LinearConstraint( [[0, 1, 0]], [0.01], [1.5] )
linear_constraint3 = LinearConstraint( [[0, 0, 1]], [0.001], [5.0] )

def split_samples(init_samples, num_split):
    samples = []
    start = 0
    each_set_n = int(len(init_samples) / num_split)
    for nsplit in range(num_split):
       sample_set = [] 
       for isamp in range(start, start + each_set_n):
           sample_set.append(init_samples[isamp])
           start = isamp
       samples.append( sample_set )
    return samples   

def gen_random(n_samples):
    total_samples = []
    for n in range(n_samples):
        dx0 = []
        for i in range(3):
              dx0.append(random.uniform(0.001, 1.0))
        total_samples.append(np.asarray(dx0))
    return total_samples

def calc_failSafe(n_opt):
    init_samples = gen_random(n_opt)
    return init_samples

def calc_energy(init_sample, phitot, mu0_exp, k_agg, Limits):    
    print("Init samples: ", init_sample)
    def calc_phi(xp): 
       area = TE.calc_dome_area( (xp[0]/xp[1]) * 1e-6, xp[1])
       phi = phitot / (area * TE.phisat)
       return phi
    nonlinear_constraint = NonlinearConstraint(calc_phi, Limits[0], Limits[1])
    try:
      ret = optimize.minimize( TE.total_energy, init_sample, method='trust-constr', args = (phitot, mu0_exp, k_agg),  constraints = [linear_constraint1, linear_constraint2,linear_constraint3, nonlinear_constraint])
      #ret = optimize.minimize( TE.total_energy, init_sample, method='trust-constr', args = (phitot, conc),  constraints = [linear_constraint1, linear_constraint2,linear_constraint3])
      print("RETURN STATUS: ", ret)
    except:
      print("Contain NaN")
      for i in range(1,n_opt_it):
          try:
             for rs in range(3):
                init_sample[rs] = random.uniform(0.001, 1.0)
             print("New sample: ", init_sample)   
             ret = optimize.minimize( TE.total_energy, init_sample, method='trust-constr', args = (phitot, mu0_exp, k_agg),  constraints = [linear_constraint1, linear_constraint2,linear_constraint3, nonlinear_constraint])
             #ret = optimize.minimize( TE.total_energy, init_sample, method='trust-constr', args = (phitot, conc),  constraints = [linear_constraint1, linear_constraint2,linear_constraint3])
             break
          except:
              print("Contain NaN")

    return ret

def multi_optimization(init_samples, phitot, Limits, branch, mu0_exp, k_agg):
    print("Doing multi optimization") 
    samples = split_samples(init_samples, 10)
    for samp in samples:
       print("Split samples: ", samp, len(samp))
       with Pool() as pool:
         result = pool.map(partial(calc_energy, phitot = phitot, mu0_exp = mu0_exp, k_agg = k_agg, Limits = Limits), samp)
       success_res, success_flag = check_success(result, phitot, Limits, branch)   
       print("Success flag: ", success_flag)
       if success_flag == 1:
           print("Successfull res: ", success_res)
           break
    print("Returned ret from multi opt: ", success_res)
    print("Is it success: ", success_flag)
    return success_res

def check_success(result, phitot, Limits, branch):
    for res in result:
       rm, theta, rp, area, ph_it, alength, r0 = calc_params(res, phitot)
       success_res = res
       success_flag = 0
       if branch == "High Phi":
          if res.success == True and ph_it > Limits[0]:
             success_res = res
             success_flag = 1
             break
       if branch == "Low Phi":  
          if res.success == True and ph_it < Limits[1]:
             success_res = res
             success_flag = 1
             break
    return success_res, success_flag

def limit_check(ret, phitot, conc, ph_it, Limits, branch, mu0_exp, k_agg):
    if branch == "Low Phi":
        if ret.success == True and ph_it < Limits[1]:
              print("All conditions satisfied")  
              success_ret = ret
        if ret.success == False or ph_it > Limits[1]:
              print("Going to do multi optimization")
              init_samples = calc_failSafe(n_opt_it)
              success_ret = multi_optimization(init_samples, phitot, Limits, branch, mu0_exp, k_agg)
    if branch == "High Phi":
        if ret.success == True and ph_it > Limits[0]:
              print("All conditions satisfied")  
              success_ret = ret
        if ret.success == False or ph_it < Limits[0]:
              print("Going to do multi optimization")
              init_samples = calc_failSafe(n_opt_it)
              success_ret = multi_optimization(init_samples, phitot, Limits, branch, mu0_exp, k_agg)
    return success_ret          

def calc_params(opt_data, phitot):
   print(opt_data) 
   theta = opt_data.x[1]
   alength = opt_data.x[0] * 1e-6
   rm = alength / theta
   rp = opt_data.x[2] * 1e-6
   r0 = (rm + rp) * np.sin(theta)
   area = TE.calc_dome_area(rm, theta)
   ph_it = phitot / (area * TE.phisat)
   return rm, theta, rp, area, ph_it, alength, r0

def random_init(phitot, mu0_exp, k_agg, init_guess = TE.x0):
    branch_select_flag = -1
    conc = (TE.phi_entire - phitot) / (V_cyt * TE.Na)
    if branch_select_flag > 0:
       phi_Llim = 0.0
       phi_Hlim = 0.1
       branch = "Low Phi"
    if branch_select_flag < 0:
       phi_Llim = 0.2
       phi_Hlim = 1.0
       branch = "High Phi"
    Limits = [phi_Llim, phi_Hlim]
    print("Limits: ", Limits)
    print("Entering optimization")
    ret = calc_energy(init_guess, phitot, mu0_exp, k_agg, Limits)
    rm, theta, rp, area, ph_it, alength, r0 = calc_params(ret, phitot)
    success_ret = limit_check(ret, phitot, conc, ph_it, Limits, branch, mu0_exp, k_agg)
    return success_ret

def coeff_calc(phitot, mu0_exp, k_agg):
      ret = random_init(phitot, mu0_exp, k_agg, init_guess = TE.x0)
      #ret = calc_energy(phitot, mu0_exp, k_agg)
      rm_val = ret.x[0] * 1e-6 / ret.x[1]
      theta_val = ret.x[1]
      area = 2 * np.pi * rm_val**2 * (1 - np.cos(theta_val))
      phi = phitot / (area * phisat)
      CI = np.sqrt( 1 / (2 * np.pi * phi * phisat))
      L = rm_val * np.sin( theta_val )
      coeff = 0.5 * phitot**-0.5 * CI * np.sqrt(1 + np.cos(theta_val)) + CI**2 * np.cos(theta_val) / L
      return coeff, rm_val, theta_val, phi, area


def Kf_calc(phitot, rm, phi, mu0_exp, theta, k_agg):
    mu0 = TE.calc_mu0(mu0_exp)
    hmean = 1/rm
    conc = (TE.phi_entire - phitot) / (V_cyt * TE.Na)
    alength = rm * theta
    area = 2 * np.pi * rm**2 * (1 - np.cos(theta))
    chem_potential = TE.chem_pot_partition(phitot, conc, alength, theta, mu0, area) / phitot  #Potential is per molecule
    mech_potential = TE.mech_potential(hmean, phi, k_agg, -k_agg / 2.0)
    Kf = Kb * TE.part_coeff * np.exp( -(chem_potential + mech_potential) / TE.RT )
    return Kf, chem_potential, mech_potential

def wave_speed(Kf, coeff, phitot, rm, theta):
    num_cyt_per_voxel = (phi_entire - phitot) / tot_num_voxels
    L = rm * np.sin(theta)
    num_voxels_under_dome = 2 * L / diffL
    num_mem_per_voxel = phitot / num_voxels_under_dome
    return coeff * (Kf * num_cyt_per_voxel - Kb * num_mem_per_voxel)

def crossing_phitot(mu0_exp, k_agg):
    ws = []
    cpot = []
    mpot = []
    rm_list = []
    theta_list = []
    df_ref = pd.read_csv("./Ws_"+ str(TE.phi_entire) + ".csv")
    r1 = df_ref[df_ref["Agg. coeff."] == k_agg]
    r2 = list(r1[r1["mu0"] == mu0_exp]["Phitot"])
    print("R2", r2[0])
    lim_value = 10
    if r2[0] - lim_value > 500.0:
       phitot_space_lim1 = r2[0] - lim_value
    else:   
       print("Breaking at: ", mu0_exp, k_agg) 
       return
    phitot_space_lim2 = r2[0] + lim_value
    if refinement == 1:
        phitot_space = np.linspace(phitot_space_lim1, phitot_space_lim2, 20)
    else:
        phitot_space = np.linspace(100, TE.phi_entire, 100)
    print("PHITOT SPACE:", phitot_space)    
    for pt in phitot_space:
       coeff, rm, theta, phi, area = coeff_calc(pt, mu0_exp, k_agg)
       Kf, chem_potential, mech_potential = Kf_calc(pt, rm, phi, mu0_exp, theta, k_agg)
       ws.append( wave_speed(Kf, coeff, pt, rm, theta) )
       cpot.append( chem_potential )
       mpot.append( mech_potential )
       rm_list.append( rm * 1e6 )
       theta_list.append( theta )
    if k_agg == select_kagg:   
      plt.figure(101)
      plt.title("Wave speeds at k_agg = " +str(k_agg))
      plt.plot(phitot_space, ws, label = "mu0 = " + str(mui), marker = "o")
      plt.legend()
      plt.xlabel("$\phi_{tot}$")
      plt.ylabel("Wave speed m/s")
      plt.ylim([-1e-6, 1e-6])
      zero_line = [0] * len(phitot_space)
      plt.plot(phitot_space, zero_line)
      plt.figure(102)
      plt.title("Chemical Potential")
      plt.plot(phitot_space, cpot, label = "mu0 = " + str(mui))
      plt.legend()
      plt.figure(103)
      plt.title("Mech. Potential")
      plt.plot(phitot_space, mpot, label = "mu0 = " + str(mui))
      plt.legend()
      plt.figure(104)
      plt.title("$R^{d}$, $\Theta$")
      plt.plot(phitot_space, rm_list, label = "$R^{d}$")
      plt.plot(phitot_space, theta_list, label = "$\Theta$")
      plt.legend()

    ws_abs = list(np.abs(np.asarray(ws)))
    """
    smallest = 1e-6
    index = 0
    for w in range(len(ws)):
        if np.abs(ws[w]) < smallest:
            smallest = ws[w]
            index = w
    """
    min_index = ws_abs.index(min(ws_abs))
    cross_phitot = phitot_space[min_index]
    near_zero_speed = min(ws_abs)
    return near_zero_speed, cross_phitot

select_kagg = -50
select_mu0 = -4.0
mu_list = []
agg_list = []
speed_list = []
stable_phitots = []
stable_energies = []
phi_list = []
for pr in range(len(param_list)):
      mu_list.append(param_list[pr][0])
      agg_list.append(param_list[pr][1])
      stable_speed, stable_phitot = crossing_phitot(param_list[pr][0], param_list[pr][1])
      print("Stable speed, search tol. ", stable_speed, search_tolerance)
      agg = param_list[pr][1]
      mui = param_list[pr][0]
      print("Parameters: ", agg, mui)
      if np.abs(stable_speed) > search_tolerance:
          speed_list.append( stable_speed * 1e9 )
          stable_phitots.append( 0 )
          stable_energies.append(np.nan)
          print("Parameters that failed search tol: ", agg, mui)
          phi_list.append( np.nan )
      else:    
          speed_list.append( stable_speed * 1e9 )
          stable_phitots.append( stable_phitot )
          ret = random_init(stable_phitot, mui, agg, init_guess = TE.x0)
          #ret = calc_energy( stable_phitot, mui, agg )
          print(stable_phitot)
          print(ret.fun)
          print(ret.x[0])
          print(ret.x[1])
          print(ret.x[2])
          rtt  = TE.total_energy([ret.x[0], ret.x[1], ret.x[2]],stable_phitot, mui, agg)
          rmtt = ret.x[0] * 1e-6 / ret.x[1]
          tttt = ret.x[1]
          rptt = ret.x[2] * 1e-6
          areatt = 2 * np.pi * rmtt**2 * (1 - np.cos(tttt))
          phtt = stable_phitot / (areatt * TE.phisat)
          phi_list.append( phtt )
          print("Recalc energy: ", ret.fun)
          stable_energies.append( ret.fun ) 
df = pd.DataFrame( columns = ["Agg. coeff.", "mu0", "Speed", "Phitot", "Energy", "Phi"])
df["Agg. coeff."] = agg_list
df["mu0"] = mu_list
df["Speed"] = speed_list
df["Phitot"] = stable_phitots
df["Energy"] = stable_energies
df["Phi" ] = phi_list
"""
fig, (ax1, ax2, ax3, ax4) = plt.subplots(4,1, figsize = (15, 10))
df_speed = df.pivot("Agg. coeff.", "mu0", "Speed").round(6)
df_phitot = df.pivot("Agg. coeff.", "mu0", "Phitot").round(6)
df_energy = df.pivot("Agg. coeff.", "mu0", "Energy").round(6)
df_phi = df.pivot("Agg. coeff.", "mu0", "Phi").round(6)
ax1 = sns.heatmap(df_speed, annot = True, ax = ax1, xticklabels = df_speed.columns.values.round(2))
ax2 = sns.heatmap(df_phitot, annot = True, ax = ax2, xticklabels = df_phitot.columns.values.round(2))
ax3 = sns.heatmap(df_energy, annot = True, ax = ax3, xticklabels = df_energy.columns.values.round(2))
ax4 = sns.heatmap(df_phi, annot = True, ax = ax4, xticklabels = df_phi.columns.values.round(2))
ax1.set_title("Wave speed (nm/s)")
ax2.set_title("$\phi_{tot}$")
ax3.set_title("Energy")
ax4.set_title("$\phi$")

plt.tight_layout()
"""
if refinement == 1:
    prefix = "rr"
else:
    prefix = ""
try:
    pd.read_csv("./" + prefix + "Ws_" + str(TE.phi_entire) + ".csv")
    df.to_csv("./" + prefix + "Ws_" + str(TE.phi_entire) + ".csv", mode = 'a',index = False, header = False)
except:    
    df.to_csv("./" + prefix + "Ws_" + str(TE.phi_entire) + ".csv", index = False)
print(df)

plt.show()      

