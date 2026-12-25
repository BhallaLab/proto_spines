#!/bin/bash
typeStim="b"
nb=3
for freq in 0.5 1.0 2.0
  do	
    for ypos in 3.0e-6 4.0e-6 5.0e-6 6.0e-6 7.0e-6
       do
          nohup python3 makeNewSpine.py --ns 1 --kagg -45.0 --mu0 -4.5 --spacing 0.75 --cytD 0.4 --nb $nb --freq $freq --freq_ratio 1.0 --ypos $ypos --bfreq 1.0 --bs 1.0 --s 8000.0 --CaTau 0.08 --typeStim $typeStim > ${typeStim}_n8000.out&
       done
  done       
