#!/bin/bash

k_agg1=-100.0

for N in 1 2 4 5 10
  do 
     for conc in 0.6 0.8 1.0
     #for phi_entire in 500.0 1000.0 1400.0 1800.0
       do 
          nohup python3 prob_comp.py --k_agg1 $k_agg1 --conc $conc --N $N > n_$conc.out &
       done
  done       

