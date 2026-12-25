import argparse
import numpy as np
import pandas as pd

chemTurnOff = False
Length = 50
Kb = 40.0
bigDia = 1.0
smallDia = 1.0
comptLen = 0.1
CaScale = 1.0
#peclet = args.pe
init_dummy = True

parser = argparse.ArgumentParser()
parser.add_argument('--kagg', type = float)
parser.add_argument('--ns', type = float)
parser.add_argument('--mu0', type = float)
parser.add_argument('--dt', type = float)
parser.add_argument('--spacing', type = float)
parser.add_argument('--cyt_conc', type = float)
parser.add_argument('--spine_create_delay', type = float, required  = True)
parser.add_argument('--tiam_conc', type = float, required  = True)
parser.add_argument('--rac_conc', type = float, required  = True)
parser.add_argument('--enz_kcat', type = float, required  = True)
parser.add_argument('--dimer_conc', type = float, required  = True)
############################################################
if chemTurnOff == False:
   parser.add_argument('--typeStim', type = str)
   parser.add_argument('--yposR', type = float, required  = True)
   parser.add_argument('--ypos', type = float, required  = True)
   parser.add_argument('--freq', type = float, required  = True)
   parser.add_argument('--bfreq', type = str, required  = True)
   parser.add_argument('--bs', type = str, required  = True)
   parser.add_argument('--nb', type = str, required  = True)
   parser.add_argument('--s', type = float, required  = True)
   parser.add_argument('--NstimL', type = float, required  = True)
   parser.add_argument('--dummy_spine_spacing', type = float, required  = True)
   parser.add_argument('--coactive', type = float, required  = True)
args = parser.parse_args()

tiam_conc = args.tiam_conc
rac_conc = args.rac_conc

num_spines = args.ns
dummy_spine_locations = []
spine_create_times = []
cyt_conc = args.cyt_conc
start_spine = ( Length * 1e-6 - (num_spines - 1) * args.dummy_spine_spacing * 1e-6 ) / 2.0  #Check if this is not zero, which means the length is not enought to support num_spines.
settling_time = 1.0
num_spines = int(args.ns)   #num_spines are num_clusters here
for n in range(0, num_spines):
    dummy_spine_locations.append(start_spine + n * args.dummy_spine_spacing * 1e-6)
    spine_create_times.append(settling_time + args.spine_create_delay)

print("SPINE LOCATIONS: ", dummy_spine_locations)
print("SPINE CREATION TIME: ", spine_create_times)

spine_create_delay = args.spine_create_delay

CaTau = 0.08
if chemTurnOff == False:
   spacing = args.spacing * 1e-6
   Rac_Metab_Reac_Kf = 0.0
   Tiam_Metab_Reac_Kf = 0.0
   chem_perturb = False
   Enz_Tiam_kcat = args.enz_kcat
   #Enz_tot_CaM_CaMKII_kcat = 4.0

   Rac_Rev_Reac_Kf = 0.5
   Tiam_Rev_Reac_Kf = 1.0

   Enz_tot_CaM_CaMKII_Km = 0.05
   Enz_Tiam_Km = 0.08
   freq = args.freq
   dtb = 1/args.freq
   num_bursts = int(args.nb)
   end_stim_time = num_bursts * dtb + 2.0
   firing_rate = freq
   Source = float(args.s)
   tiam_dependency = False
   bg = False
   num_stim_locations = args.NstimL
   start_stim = ( Length * 1e-6 - (num_stim_locations - 1) * spacing ) / 2.0  #Check if this is not zero, which means the length is not enought to support num_spines.
   glut_stim_times = []
   glut_stim_locations = []
   glut_stim_y = []
   delay = 0
   stim_type = []
   burst_num_pulse = 10
   ypos_ratio = 1.0
   bg_stim_type = args.typeStim


settling_time = 0.0
spine_create_delay = args.spine_create_delay
def calcTaper():
  taper = (bigDia - smallDia) / (Length / comptLen)
  return taper


dimer_conc = args.dimer_conc - cyt_conc


mem_diffConst = 0.0
###########################################################
mu0_exp = args.mu0
k_agg =  args.kagg
k_agg2 = -k_agg / 2.0
fix_conc = False
taper = calcTaper()
###########################################################
def stim_loc_specific(stim_loc, num_bursts, dtb_loc, offset, release_height):
   for i in range(int(num_bursts)):
       print("ADDING STIM: ", stim_loc)
       glut_stim_times.append( settling_time + i * dtb_loc + offset )  #The stimuli for second spine is offset till the stimuli to the first is over.
       glut_stim_locations.append( stim_loc )
       glut_stim_y.append( release_height )

df_stim_times = pd.DataFrame()
def poisson_stim_loc_specific(stim_loc, num_bursts, offset, release_height):
   exp_times = np.random.exponential(1 / freq, num_bursts)
   previous = 0
   individual_stim_list = []
   for i in range( int(num_bursts) ):
          glut_stim_times.append( settling_time + (previous + exp_times[i]) + offset )  #The stimuli for second spine is offset till the stimuli to the first is over.
          individual_stim_list.append( settling_time + (previous + exp_times[i]) + offset )
          glut_stim_locations.append( stim_loc )
          glut_stim_y.append( release_height )
          previous = previous + exp_times[i]
   df_stim_times[str(stim_loc * 1e6)] = individual_stim_list
   print(glut_stim_times)


deletion_delay = 0
allowDeletion = False
if chemTurnOff == False:
   stim_loc_list = []
   if int(args.NstimL) > 0:
        for nstim in range(int(num_stim_locations)):
            stim_loc_list.append(start_stim + nstim * spacing)
        print("STIM LOCS: ", stim_loc_list)
        if args.coactive == 0.0:
            print("NON COACTIVE: ", nstim)
            stim_loc_specific(stim_loc_list[0], int(num_bursts), dtb, args.spine_create_delay, args.ypos * 1e-6)
        if args.coactive == 1.0:
           for nstim in range(1, int(num_stim_locations)):
               print("COACTIVE: ", nstim)
               stim_loc_specific(stim_loc_list[nstim], int(num_bursts), dtb, args.spine_create_delay, args.ypos * 1e-6)

   
   runtime = glut_stim_times[-1] + 120
   print("GLUT STIM LOCATIONS: ", glut_stim_locations)
   print("GLUT STIM times: ", glut_stim_times)
   stim_start_time = min(glut_stim_times) - 1.0
   stim_end_time = max(glut_stim_times) + 1.0
   print("Stim start and end times: ", stim_start_time, stim_end_time)
   print("STIM TIMES: ", glut_stim_times)
   print("STIM Y: ", glut_stim_y)
   for i in range(int(len(glut_stim_times))):
        stim_type.append({"stim" : args.typeStim})
else:
   runtime = 200

##########################################################   





if chemTurnOff:
     tag_string = "CytConc_" + str(args.cyt_conc) + "_freq_i_" + str(args.freq_interleaved) + "_spine_create_delay_" + str(args.spine_create_delay) + "_spine_spacing_" + str(args.dummy_spine_spacing)
else:
     tag_string = "NstimL_" + str(args.NstimL) + "_nb_" + str(num_bursts) + "_kcat_" + str(Enz_Tiam_kcat) + "_tiam_" + str(tiam_conc) + "_freq_" + str(args.freq) + "_rac_" + str(rac_conc)+ "_dimer_" + str(args.dimer_conc)


df_stim_times.to_csv("./" + tag_string + "PoissonStim.csv")
