import heatPanel
from difflib import SequenceMatcher
import numpy as np
import pandas as pd
import h5py

def contiguous_chunk(array):
     if len(array) > 0:
        cdict = {}
        start = array[0]
        count = 0
        i = 0
        while i < len(array) - 1:
            #print(array[i], array[i + 1])
            if array[i + 1] == array[-1]:
                cdict[str(count)] = [start, array[i + 1]]
                break
            if array[i+1] - array[i] > 1:
                cdict[str(count)] = [start, array[i]]
                start = array[i + 1]
                count += 1
            i = i + 1    
     else:
         cdict = {}
     count_dict = {}    
     if len(cdict) > 0:
        for i in range(len(cdict)):
            count_dict[str(i)] = 0
     return cdict, count_dict

detect_threshold = 0.9

def add_decide(s):
    for i in s:
        if i >= detect_threshold:
            flag = False
            break
        elif i <= detect_threshold:
            flag = True
    return flag        

bfreq_list = [1.0]
trial_list = np.arange(0, 25, 1)
kcat_list = [20.0, 50.0, 200.0]

            

for bfreq in bfreq_list:
    for kcat in kcat_list:
        for trial in trial_list:
           print(bfreq, trial, kcat)  
           df = heatPanel.extract_heat_data(bfreq, trial, kcat)
           all_chunks = []
           mem_threshold = 20
           time = list(df["Time (s)"])
           time = list(set(time))
           time.sort()
           chunk_size_um = []
           time.sort(reverse = True)
           prev_time = time[0]
           print("Init prev time: ", prev_time)
           for t in time:
                values = list( df[df["Time (s)"] == t]["value"] )
                value_indices = np.where(np.asarray(values) > mem_threshold)[0]
                cdict, count_dict = contiguous_chunk(value_indices)
                if len(all_chunks) == 0:
                    for cd in range(len(cdict)):
                        all_chunks.append(list( np.arange(cdict[str(cd)][0], cdict[str(cd)][1], 1) ))
                        chunk_size_um.append((cdict[str(cd)][1] - cdict[str(cd)][0]) * 20e-9)
                    life_list = [abs(t - prev_time)] * len(all_chunks)
                if len(all_chunks) > 0:
                    #Finding if the new vec matches any old ones. Then add life time to that chunk
                    for cd in range(len(cdict)):
                          similarities = []
                          for ac in range(len(all_chunks)):
                                   sm = SequenceMatcher(None, np.arange(cdict[str(cd)][0], cdict[str(cd)][1], 1), all_chunks[ac])
                                   similarities.append(sm.ratio())
                                   if sm.ratio() > detect_threshold: #Check
                                         life_list[ac] += abs(t - prev_time)
                                         chunk_size_um[ac] = (cdict[str(cd)][1] - cdict[str(cd)][0]) * 20e-9 * 1e6
                          decision = add_decide(similarities)
                          #Check if the new vec is similar to any old one. Else add that chunk to the list
                          if decision == True:
                             life_list.append(abs(t - prev_time))
                             print("Adding: ", cdict[str(cd)])
                             all_chunks.append(np.arange(cdict[str(cd)][0], cdict[str(cd)][1], 1))
                             chunk_size_um.append((cdict[str(cd)][1] - cdict[str(cd)][0]) * 20e-9)
                prev_time = t
                print("Sizes: " , len(chunk_size_um))
                print("All chunks: ", len(all_chunks))
                print("Time: ", t)
                print("kcat, bfreq: ", kcat, bfreq)
                print("Sizes are: ", chunk_size_um)
           x_locs = []  
           for i in range(len(all_chunks)):
              if len(all_chunks[i]) > 0:
                  x_locs.append(10e-6 + all_chunks[i][0] * 20e-9)
              fin_sim_check = []
              for j in range(i + 1, len(all_chunks)):
                    sm = SequenceMatcher(None, all_chunks[i], all_chunks[j])
                    fin_sim_check.append(sm.ratio())
                    if sm.ratio() > detect_threshold:
                            print("Duplicate exists")
                            print(all_chunks[i], all_chunks[j])
                 
           C_zone = []
           NC_zone = []
           C_zone_life = []
           NC_zone_life =[]
           print(x_locs)
           for x in range(len(x_locs)):
                if (x_locs[x] < 25e-6 and x_locs[x] > 11e-6) or (x_locs[x] > 35e-6 and x_locs[x] < 39e-6):
                      NC_zone.append(x_locs[x])
                      NC_zone_life.append(life_list[x])
                if x_locs[x] > 25e-6 and x_locs[x] < 35e-6:
                      C_zone.append(x_locs[x])
                      C_zone_life.append(life_list[x])

           print("C zone: ", C_zone)
           print(C_zone_life) 
           print("NC zone: ", NC_zone)
           print(NC_zone_life) 
           with h5py.File("life_data.hdf5", "a") as f:
               f.create_dataset("Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial) + "_C", data = np.mean(C_zone_life))
               f.create_dataset("Freq_" + str(bfreq) + "_Kcat_" + str(kcat) + "_trial_" + str(trial) + "_NC", data = np.mean(NC_zone_life))

