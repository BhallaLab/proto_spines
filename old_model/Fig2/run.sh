#!/bin/bash

for k_agg1 in -65.0
  do 
     for phi_entire in 2000.0 3000.0 4000.0 5000.0 6000.0 7000.0 8000.0
       do 
          nohup python3 prob_comp.py --k_agg1 $k_agg1 --phi_entire $phi_entire > $phi_entire.out &
       done
  done       

