#!/bin/bash
cytD=0.4
ns=4
delay=2.0
#for cyt_conc in 0.15e-3 0.25e-3 0.35e-3 0.45e-3 
#for cyt_conc in 0.55e-3 0.65e-3 0.75e-3
#for cyt_conc in 0.1e-3 0.2e-3 0.3e-3 0.4e-3 
for cyt_conc in 0.5e-3 0.6e-3 0.7e-3
#for cyt_conc in 0.8e-3 0.9e-3
  do
    #for dummy_spine_spacing in 0.2 0.3 0.4 0.5
    for dummy_spine_spacing in 0.6 0.7 0.8 0.9 1.0
    #for dummy_spine_spacing in 0.8 0.9 1.1 1.2 1.3 1.4
         do
          nohup python3 makeNewSpine.py --ns $ns --kagg -100.0 --mu0 -4.5 --cytD $cytD --dummy_spine_spacing $dummy_spine_spacing --cyt_conc $cyt_conc --spine_create_delay $delay > ${ns}_${cyt_conc}_${dummy_spine_spacing}_${delay}.out&
         done
  done
