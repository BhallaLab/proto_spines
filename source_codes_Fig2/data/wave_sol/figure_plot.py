import numpy as np
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
from scipy import optimize
import aggregation_energy as AE
import totalEnergy_wave_calc as TE
import tag  
import seaborn as sns
sns.set_context("poster")


search_tolerance = 2e-9
Kb = tag.Kb
diffL = TE.diffL
tot_num_voxels = int(tag.Length * 1e-6 / diffL)

fig, axs = plt.subplots(2, 2, figsize = (12, 12))


def calc_energy(phitot, mu0RT, k_agg, phi_entire):
      mu0 = mu0RT * TE.RT
      conc = (phi_entire - phitot) / (TE.V_cyt * TE.Na)
      ret = optimize.minimize( TE.total_energy, x0=TE.x0, bounds = (TE.rmbounds,TE.tbounds,TE.rpbounds),args=(phitot,TE.phisat, TE.khat, TE.fs, TE.k, 1, 0, 0, 0, conc, mu0, k_agg),method = 'L-BFGS-B', options = {'ftol':1e-12} )
      return ret, conc


def coeff_calc(phitot, mu0RT, k_agg, phi_entire):
      ret, conc = calc_energy(phitot, mu0RT, k_agg, phi_entire)
      rm_val = ret.x[0] * 1e-6
      theta_val = ret.x[1]
      area = 2 * np.pi * rm_val**2 * (1 - np.cos(theta_val))
      phi = phitot / (area * TE.phisat)
      CI = np.sqrt( 1 / (2 * np.pi * phi * TE.phisat))
      L = rm_val * np.sin( theta_val )
      coeff = 0.5 * phitot**-0.5 * CI * np.sqrt(1 + np.cos(theta_val)) + CI**2 * np.cos(theta_val) / L
      return coeff, rm_val, theta_val, phi, area, conc


def Kf_calc(phitot, rm, phi, conc, mu0RT, theta, k_agg, phi_entire):
    mu0 = mu0RT * TE.RT
    hmean = 1/rm
    chem_potential = TE.chem_pot_partition(phitot, conc, rm * 1e6, theta, mu0)
    mech_potential = AE.mech_potential(hmean, phi, k_agg)
    Kf = Kb * TE.part_coeff * np.exp( -(chem_potential + mech_potential) / TE.RT )
    return Kf, chem_potential, mech_potential

def wave_speed(Kf, coeff, phitot, rm, theta, phi_entire):
    num_cyt_per_voxel = (phi_entire - phitot) / tot_num_voxels
    L = rm * np.sin(theta)
    num_voxels_under_dome = 2 * L / diffL
    num_mem_per_voxel = phitot / num_voxels_under_dome
    return coeff * (Kf * num_cyt_per_voxel - Kb * num_mem_per_voxel)


def crossing_phitot(mu0RT, k_agg, phi_entire):
    ws = []
    cpot = []
    mpot = []
    rm_list = []
    theta_list = []

    for pt in phitot_space:
       coeff, rm, theta, phi, area, conc = coeff_calc(pt, mu0RT, k_agg, phi_entire)
       Kf, chem_potential, mech_potential = Kf_calc(pt, rm, phi, conc, mu0RT, theta, k_agg, phi_entire)
       ws.append( wave_speed(Kf, coeff, pt, rm, theta, phi_entire) )
       cpot.append( chem_potential )
       mpot.append( mech_potential )
       rm_list.append( rm * 1e6 )
    
    ws_abs = list(np.abs(np.asarray(ws)))
    min_index = ws_abs.index(min(ws_abs))
    cross_phitot = phitot_space[min_index]
    near_zero_speed = min(ws_abs)
    return near_zero_speed, cross_phitot



mu_list = [-3.5, -4.0, -4.5, -5.0, -5.5, -6.0, -6.5]
phi_entire_list = [2000, 4000, 6000]
select_k_agg = -4

## PLotting all wave speeds for different phitots for a single phi_entire to demonstrate the method
select_phi_entire = 4000
select_mu0 = mu_list

for mui in select_mu0:
  mu0RT = mui * (1 / 0.593)  
  phitot_space = np.linspace(1, select_phi_entire/1.7, 1000)
  ws = []
  for pt in phitot_space:
    coeff, rm, theta, phi, area, conc = coeff_calc(pt, mu0RT, select_k_agg, select_phi_entire)
    Kf, chem_potential, mech_potential = Kf_calc(pt, rm, phi, conc, mu0RT, theta, select_k_agg, select_phi_entire)
    ws.append( wave_speed(Kf, coeff, pt, rm, theta, select_phi_entire) )

  axs[0,1].plot(phitot_space, np.asarray(ws) * 1e9, label = "$\mu_{0}$ = " + str(mui))
axs[0,1].plot(phitot_space, [0] * len(phitot_space), linestyle = '--')
axs[0,1].legend()
axs[0,1].set_xlabel("$\phi_{tot}$")
axs[0,1].set_ylabel("$W_{s}$ nm/s")
axs[0,1].set_ylim([-150, 500])
##


## Plotting wave speeds that cross the zero line
stable_colors= ['b', 'c', 'm']
count = 0
for phi_entire in phi_entire_list:
  phitot_space = np.linspace(1, phi_entire/1.7, 1000)
  mu_ws_stable = []
  mu_phitot_stable = []
  mu_ws = []
  mu_phitot = []
  mu_stable = []
  r0_stable = []
  Ld_stable = []
  for mui in mu_list:
     mu0RT = mui * ( 1 / 0.593 )
     stable_speed, stable_phitot = crossing_phitot(mu0RT, select_k_agg, phi_entire)
     ret, conc =  calc_energy(stable_phitot, mu0RT, select_k_agg, phi_entire)
     rm = ret.x[0] * 1e-6
     theta = ret.x[1]
     rp = ret.x[2] * 1e-6
     r0 = (rm + rp) * np.sin(theta) * 1e6
     Ld = (rm) * np.sin(theta) * 1e6
     if np.abs(stable_speed) < search_tolerance:
        mu_ws_stable.append(stable_speed)
        mu_stable.append(mui)
        mu_ws.append(stable_speed)
        mu_phitot_stable.append(stable_phitot)
        mu_phitot.append(stable_phitot)
        r0_stable.append(r0)
        Ld_stable.append(Ld)
     else:
        mu_ws.append(stable_speed) 
        mu_phitot.append(stable_phitot)

  axs[1, 0].plot(mu_list, mu_phitot, 'white', marker = "o", markerfacecolor = 'white')
  axs[1, 0].plot(mu_stable, mu_phitot_stable, stable_colors[count], marker = "o", label = "$\phi_{entire}$ = " +str(phi_entire))
  axs[1, 0].set_xticks(mu_list, mu_list, rotation = 'vertical')
  axs[1, 0].set_xlabel("$\mu_{0}$ (kcal/mol)")
  
  axs[1, 1].plot(mu_stable, r0_stable, stable_colors[count], marker = "o", label = "$\phi_{entire}$ = " +str(phi_entire))
  axs[1, 1].plot(mu_stable, Ld_stable, stable_colors[count], marker = "*", label = "$\phi_{entire}$ = " +str(phi_entire))
  axs[1, 1].set_xticks(mu_list, mu_list, rotation = 'vertical')
  axs[1, 1].set_xlabel("$\mu_{0}$ (kcal/mol)")
  count = count + 1
axs[1,0].set_ylabel("$\phi_{tot}$")  
axs[1, 1].set_ylabel("$r_{0}$")
axs[1,0].legend()
plt.show()
