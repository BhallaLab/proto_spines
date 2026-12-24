import numpy as np
import random
import pandas as pd


def pSpike(rate, T):
    spike_times = []
    t = 0
    while t < T:
       interval = -np.log(np.random.rand()) / rate
       t = t + interval
       if t < T:
          spike_times.append(t)
    print("H CV :", calc_cv(np.diff(spike_times)))
    print("# samples: ", len(spike_times))
    return spike_times

def sine_series(T, rate, dt):
    time_series = np.arange(0, T, dt)
    trate = rate * np.sin(f * np.pi * 1 * time_series)
    return trate
    
def IpSpike(rate, T, dt):
    trate = sine_series(T, rate, dt)
    n_bins = len(trate)
    spikes = np.random.rand(n_bins) < trate * dt
    spike_times = np.nonzero(spikes)[0] * dt
    print("IH CV :", calc_cv(np.diff(spike_times)))
    print("# samples: ", len(spike_times))
    return spike_times

def scaling_bg_freq(bg_freq, T, dt):
    it_trials = IpSpike(bg_freq, T, dt)
    t_trials = pSpike(bg_freq, T)
    ratio = int( len(t_trials) / len(it_trials) )
    return ratio

def convert_to_bins(series, T, dt):
    bin_spikes = [0] * int(T/dt)
    for i in range(len(series)):
       current_time_index = int(series[i] / dt)
       bin_spikes[current_time_index] += 1
    return bin_spikes

def switch_state(rate, bin_spikes_ref, bin_spikes_syn, p, q):
    if q >1:
       print("Switch probability > 1")
    print(p, q)
    for num in range(len(bin_spikes_syn)):
        switch_prob = random.random()
        if switch_prob < np.sqrt(q):
           bin_spikes_syn[num] = bin_spikes_ref[num]
    return bin_spikes_syn
    

def find_till_CV(rate, T, dt, C, num_synapse, bg_length): #num_synapse is to scale the frequency into frequency per synapse
    p = (rate / num_synapse) * dt #Converting firing rate to probability
    q = C / (p - p**2)

    #Very Very important adjust C such that q < 1, esle the correlations cannot be maintained

    ref_train = pSpike(rate / num_synapse, T)
    ref_bin_spikes = convert_to_bins(ref_train, T, dt)
    all_synapse_bins = []
    all_synapse_times = []
    all_synapse_locations = []
    start_syn = 25.0
    for syn in range(num_synapse):
        syn_train = pSpike( rate / num_synapse, T)
        bin_spikes_syn = convert_to_bins(syn_train, T, dt)
        bin_spikes_syn_switch = switch_state(rate, ref_bin_spikes, bin_spikes_syn, p, q)
        all_synapse_bins.append(bin_spikes_syn_switch)
        firing_times = np.where(np.asarray(bin_spikes_syn_switch) > 0)[0] * dt
        #firing_times = firing_times[:-truncation_length] #Truncatin length to match with the bg times
        all_synapse_times += list(firing_times)
        locations = [random.uniform(start_syn, start_syn+1) for _ in range(len(firing_times))]
        all_synapse_locations += list(locations)
        start_syn +=1
    df = pd.DataFrame()
    df["times"] = all_synapse_times
    df["locs"] = np.asarray(all_synapse_locations) * 1e-6
    truncation_length = len(all_synapse_times) - bg_length
    print("length: ", len(all_synapse_times))
    print("Truncation: ", truncation_length)
    print("Before: ", len(df))
    deletion_list = []
    if truncation_length > 0:
      for dle in range(truncation_length):
          select_del = random.randint(0, len(all_synapse_times) - 1)
          if select_del not in deletion_list:
             deletion_list.append(select_del)
    print(deletion_list)
    df.drop(deletion_list, inplace = True)
    print("After: ", len(df))
    df.to_csv("./data.csv")
    df_sorted = df.sort_values("times")
    df_sorted.to_csv("sorted.csv")
    print("Updated CV :", calc_cv(np.diff(list(df_sorted["times"]))))
    updated_CV = calc_cv(np.diff(list(df_sorted["times"])))
    return list(df_sorted["times"]), list(df_sorted["locs"]), updated_CV

def neiburCorr(rate, T, dt, C, num_synapse, bg_length):
    flag = False
    updated_CV = np.nan
    while flag == False:
       print("Iterating till desired CV", updated_CV)
       stim_times, stim_locs, updated_CV = find_till_CV(rate, T, dt, C, num_synapse, bg_length) 
       if abs(1.0 - updated_CV) < 0.1:
          flag = True
    print("Final CV: ", updated_CV)
    return (stim_times, stim_locs)

def calc_cv(isi):
    return np.std(isi) / np.mean(isi)
