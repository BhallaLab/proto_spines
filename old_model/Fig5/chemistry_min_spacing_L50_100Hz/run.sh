#!/bin/bash
typeStim="b"
yposR=1.0
NstimL=2
source_g=8000
cyt_conc=0.0002
#dummy_spine_spacing=2.0
ns=2
ypos=0.25
nb=7
coactive=0.0
#for spacing in 0.75 1.0 2.0 4.0 6.0 8.0

#for spacing in 0.5 1.0 2.0 4.0 8.0
#for spacing in 0.25 0.5 0.75
#for spacing in 1.0 2.0 4.0 8.0
for spacing in 10 12 14 16
  do	
    #for freq in 0.5 1.0 2.0 3.0 5.0
    for freq in 0.25
    #for freq in 1.5 1.75 2.0 3.0
       do
          nohup python3 makeNewSpine.py --ns $ns --kagg -100.0 --mu0 -4.5 --spacing $spacing --nb $nb --freq $freq --yposR $yposR --ypos $ypos --bfreq 1.0 --bs 1.0 --s $source_g --typeStim $typeStim --spine_create_delay 5.0 --NstimL $NstimL --cyt_conc $cyt_conc  --dummy_spine_spacing $spacing --coactive $coactive > ${coactive}_${freq}_${NstimL}_${spacing}.out&
       done
  done       
