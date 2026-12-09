#!/bin/bash
cytD=0.4
ns=2
delay=10.0
#for cyt_conc in 0.1e-3 0.2e-3
for cyt_conc in 0.1e-3 0.2e-3 0.4e-3 0.6e-3 0.8e-3
  do
    for dummy_spine_spacing in 0.2 0.3 0.4 0.5
    #for dummy_spine_spacing in 0.75 1.0 1.25 1.5
    #for dummy_spine_spacing in 0.75 1.5
         do
          nohup python3 makeNewSpine.py --ns $ns --kagg -100.0 --mu0 -4.5 --cytD $cytD --dummy_spine_spacing $dummy_spine_spacing --cyt_conc $cyt_conc --spine_create_delay $delay > ${ns}_${cyt_conc}_${dummy_spine_spacing}_${delay}.out&
         done
  done
