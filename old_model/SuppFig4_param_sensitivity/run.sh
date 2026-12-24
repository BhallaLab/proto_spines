#!/bin/bash
typeStim="b"
yposR=1.0
NstimL=1
source_g=8000
cyt_conc=0.0002
#dummy_spine_spacing=2.0
ns=1
ypos=0.75
nb=6
coactive=0.0
spacing=0.0
#for spacing in 0.75 1.0 2.0 4.0 6.0 8.0

#for spacing in 0.5 1.0 2.0 4.0 8.0
for enz_kcat in 50.0
  do	
    for tiam_conc in 0.0005 0.001 0.002 0.004
       do
          for rac_conc in 0.0005 0.001 0.002 0.004
             do
             for dimer_conc in 0.0005 0.001 0.002 0.004
                do
                   nohup python3 makeNewSpine.py --ns $ns --kagg -100.0 --mu0 -4.5 --spacing 0.0 --nb $nb --freq 0.5 --yposR $yposR --ypos $ypos --bfreq 1.0 --bs 1.0 --s $source_g --typeStim $typeStim --spine_create_delay 5.0 --NstimL $NstimL --cyt_conc $cyt_conc  --dummy_spine_spacing $spacing --coactive $coactive --tiam_conc $tiam_conc --rac_conc $rac_conc --enz_kcat $enz_kcat --dimer_conc $dimer_conc > ${tiam_conc}_${rac_conc}_${enz_kcat}_${dimer_conc}.out&
                done
             done

       done
  done       
