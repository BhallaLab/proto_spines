#!/bin/bash


for agg in -45.0 -50.0 -55.0 -60.0 -65.0
  do	
    for mu in -4.5
       do
          nohup python3 wave_sol.py --kagg $agg --mu $mu > n_${mu}_${agg}.out &
       done
  done       
