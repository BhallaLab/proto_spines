//genesis
// kkit Version 11 flat dumpfile
// Diffusion constants (m^2/s, DiffConst field of kpool) folded in 20 Dec 2026, as
// previously set at run time by make_fig4_data.set_diffusion: from the molecular
// weight, D = (21.83482335 / cbrt(MW in Da) - 0.14591424) um^2/s (prot_wt.xml);
// Ca 20 um^2/s; Rac_GTP and Rac_GDP at 22 kDa; summed totals, Tiam_Metab and
// Rac_Metab 0; enzyme complexes 0.
 
// Saved on Sun Dec 20 14:38:20 2026
 
include kkit {argv 1}
 
FASTDT = 0.001
SIMDT = 0.001
CONTROLDT = 0.1
PLOTDT = 0.1
MAXTIME = 100
TRANSIENT_TIME = 2
VARIABLE_DT_FLAG = 0
DEFAULT_VOL = 1.049e-20
VERSION = 11.0
setfield /file/modpath value ~/scripts/modules
kparms
 
//genesis

initdump -version 3 -ignoreorphans 1
simobjdump doqcsinfo filename accessname accesstype transcriber developer \
  citation species tissue cellcompartment methodology sources \
  model_implementation model_validation x y z
simobjdump table input output alloced step_mode stepsize x y z
simobjdump xtree path script namemode sizescale
simobjdump xcoredraw xmin xmax ymin ymax
simobjdump xtext editable
simobjdump xgraph xmin xmax ymin ymax overlay
simobjdump xplot pixflags script fg ysquish do_slope wy
simobjdump group xtree_fg_req xtree_textfg_req plotfield expanded movealone \
  link savename file version md5sum mod_save_flag x y z
simobjdump geometry size dim shape outside xtree_fg_req xtree_textfg_req x y \
  z
simobjdump kpool DiffConst CoInit Co n nInit mwt nMin vol slave_enable \
  geomname xtree_fg_req xtree_textfg_req x y z
simobjdump kreac kf kb notes xtree_fg_req xtree_textfg_req x y z
simobjdump kenz CoComplexInit CoComplex nComplexInit nComplex vol k1 k2 k3 \
  keepconc usecomplex notes xtree_fg_req xtree_textfg_req link x y z
simobjdump stim level1 width1 delay1 level2 width2 delay2 baselevel trig_time \
  trig_mode notes xtree_fg_req xtree_textfg_req is_running x y z
simobjdump xtab input output alloced step_mode stepsize notes editfunc \
  xtree_fg_req xtree_textfg_req baselevel last_x last_y is_running x y z
simobjdump kchan perm gmax Vm is_active use_nernst notes xtree_fg_req \
  xtree_textfg_req x y z
simobjdump transport input output alloced step_mode stepsize dt delay clock \
  kf xtree_fg_req xtree_textfg_req x y z
simobjdump proto x y z
simobjdump text str
simundump geometry /kinetics/geometry 0 1.0529e-20 3 sphere "" white black 0 \
  0 0
simundump text /kinetics/notes 0 ""
call /kinetics/notes LOAD \
""
simundump text /kinetics/geometry/notes 0 ""
call /kinetics/geometry/notes LOAD \
""
simundump group /kinetics/CaMKII_gr 0 blue green x 0 1 "" defaultfile \
  defaultfile.g 0 0 0 6076 5222 0
simundump text /kinetics/CaMKII_gr/notes 0 ""
call /kinetics/CaMKII_gr/notes LOAD \
""
simundump kpool /kinetics/CaMKII_gr/CaMKII 0 1.06150383e-13 70.001 70.001 442.23 442.23 \
  0 0 6.3175 0 /kinetics/geometry palegreen purple 9441 7973 0
simundump text /kinetics/CaMKII_gr/CaMKII/notes 0 \
  "Huge conc of CaMKII. In PSD it is 20-40% of protein, so we assume it is around 2.5% of protein in spine as a whole. This level is so high it is unlikely to matter much if we are off a bit. This comes to about 70 uM."
call /kinetics/CaMKII_gr/CaMKII/notes LOAD \
"Huge conc of CaMKII. In PSD it is 20-40% of protein, so we assume it is around 2.5% of protein in spine as a whole. This level is so high it is unlikely to matter much if we are off a bit. This comes to about 70 uM."
simundump kpool /kinetics/CaMKII_gr/CaMKII_CaM 0 1.06150383e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry palegreen purple 7438 8000 0
simundump text /kinetics/CaMKII_gr/CaMKII_CaM/notes 0 ""
call /kinetics/CaMKII_gr/CaMKII_CaM/notes LOAD \
""
simundump kpool /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM 0 1.06150383e-13 0 0 0 0 0 0 \
  6.3175 0 /kinetics/geometry palegreen purple 8203 7758 0
simundump text /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM/notes 0 \
  "From Hanson and Schulman, the thr286 is responsible for autonomous activation of CaMKII."
call /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM/notes LOAD \
"From Hanson and Schulman, the thr286 is responsible for autonomous activation of CaMKII."
simundump kpool /kinetics/CaMKII_gr/CaMKII_p_p_p 0 1.06150383e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry cyan purple 8229 7338 0
simundump text /kinetics/CaMKII_gr/CaMKII_p_p_p/notes 0 \
  "From Hanson and Schulman, the CaMKII does a lot of autophosphorylation just after the CaM is released. This prevents further CaM binding and renders the enzyme quite independent of Ca."
call /kinetics/CaMKII_gr/CaMKII_p_p_p/notes LOAD \
"From Hanson and Schulman, the CaMKII does a lot of autophosphorylation just after the CaM is released. This prevents further CaM binding and renders the enzyme quite independent of Ca."
simundump kpool /kinetics/CaMKII_gr/CaMKII_thr286 0 1.06150383e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry red purple 6565 6921 0
simundump text /kinetics/CaMKII_gr/CaMKII_thr286/notes 0 \
  "I am not sure if we need to endow this one with a lot of enzs. It is likely to be a short-lived intermediate, since it will be phosphorylated further as soon as the CAM falls off."
call /kinetics/CaMKII_gr/CaMKII_thr286/notes LOAD \
"I am not sure if we need to endow this one with a lot of enzs. It is likely to be a short-lived intermediate, since it will be phosphorylated further as soon as the CAM falls off."
simundump kpool /kinetics/CaMKII_gr/CaMK_thr306 0 1.06150383e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry palegreen purple 8254 7126 0
simundump text /kinetics/CaMKII_gr/CaMK_thr306/notes 0 \
  "This forms due to basal autophosphorylation, but I think it has to be considered as a pathway even if some CaM is floating around. In either case it will tend to block further binding of CaM, and will not display any enzyme activity. See Hanson and Schulman JBC 267:24 pp17216-17224 1992"
call /kinetics/CaMKII_gr/CaMK_thr306/notes LOAD \
"This forms due to basal autophosphorylation, but I think it has to be considered as a pathway even if some CaM is floating around. In either case it will tend to block further binding of CaM, and will not display any enzyme activity. See Hanson and Schulman JBC 267:24 pp17216-17224 1992"
simundump kpool /kinetics/CaMKII_gr/tot_CaM_CaMKII 0 0.0 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry green purple 5410 7851 0
simundump text /kinetics/CaMKII_gr/tot_CaM_CaMKII/notes 0 ""
call /kinetics/CaMKII_gr/tot_CaM_CaMKII/notes LOAD \
""
simundump kenz /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 0 0 0 0 0 \
  6.3175 0.038406 24 6 0 0 "" red green "" 7611 7628 0
simundump text /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305/notes 0 \
  "Rates from autocamtide phosphorylation, from Hanson and Schulman JBC 267:24 17216-17224 1992. Jan 1 1998: Speed up 12x to match fig 5."
call /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305/notes LOAD \
"Rates from autocamtide phosphorylation, from Hanson and Schulman JBC 267:24 17216-17224 1992. Jan 1 1998: Speed up 12x to match fig 5."
simundump kenz /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 0 0 0 0 0 \
  6.3175 0.0032005 2 0.5 0 0 "" red green "" 8874 7914 0
simundump text /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286/notes 0 ""
call /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286/notes LOAD \
""
simundump kenz /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII 0 0 0 0 \
  0 6.3175 0.062851 16 4 0 0 "" 27 53 "" 5680 8270 0
simundump text /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII/notes 0 \
  ""
call /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII/notes LOAD \
""
simundump kpool /kinetics/CaMKII_gr/tot_autonomous_CaMKII 0 0.0 0 0 0 0 0 0 \
  6.3175 0 /kinetics/geometry 63 purple 6029 6004 0
simundump text /kinetics/CaMKII_gr/tot_autonomous_CaMKII/notes 0 ""
call /kinetics/CaMKII_gr/tot_autonomous_CaMKII/notes LOAD \
""
simundump kenz /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 0 0 0 0 0 \
  6.3175 0.024931 24 6 0 0 "" red green "" 9001 6108 0
simundump text /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305/notes 0 \
  "See Hanson and Schulman again, for afterburst rates of phosph."
call /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305/notes LOAD \
"See Hanson and Schulman again, for afterburst rates of phosph."
simundump kenz /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 0 0 0 0 0 \
  6.3175 0.0020776 2 0.5 0 0 "" red green "" 8963 6459 0
simundump text /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286/notes 0 ""
call /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286/notes LOAD \
""
simundump kpool /kinetics/CaMKII_gr/tot_act_CaMKII 0 0.0 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry 0 black 5649 6379 0
simundump text /kinetics/CaMKII_gr/tot_act_CaMKII/notes 0 ""
call /kinetics/CaMKII_gr/tot_act_CaMKII/notes LOAD \
""
simundump kreac /kinetics/CaMKII_gr/CaMKII_bind_CaM 0 7.9145 25 "" white \
  purple 9748 7176 0
simundump text /kinetics/CaMKII_gr/CaMKII_bind_CaM/notes 0 \
  "This is tricky. There is some cooperativity here arising from interactions between the subunits of the CAMKII holoenzyme. However, the stoichiometry is 1. Kb/Kf = 6e4 #/cell. Rate is fast (see Hanson et al Neuron 12 943-956 1994) so lets say kb = 10. This gives kf = 1.6667e-4 H&S AnnRev Biochem 92 give tau for dissoc as 0.2 sec at low Ca, 0.4 at high. Low Ca = 100 nM = physiol."
call /kinetics/CaMKII_gr/CaMKII_bind_CaM/notes LOAD \
"This is tricky. There is some cooperativity here arising from interactions between the subunits of the CAMKII holoenzyme. However, the stoichiometry is 1. Kb/Kf = 6e4 #/cell. Rate is fast (see Hanson et al Neuron 12 943-956 1994) so lets say kb = 10. This gives kf = 1.6667e-4 H&S AnnRev Biochem 92 give tau for dissoc as 0.2 sec at low Ca, 0.4 at high. Low Ca = 100 nM = physiol."
simundump kreac /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM 0 158.32 0.5 "" \
  white purple 9635 6364 0
simundump text /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM/notes 0 \
  "Affinity is up 1000X. Time to release is about 20 sec, so the kb is OK at 0.1 This makes Kf around 1.6666e-3"
call /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM/notes LOAD \
"Affinity is up 1000X. Time to release is about 20 sec, so the kb is OK at 0.1 This makes Kf around 1.6666e-3"
simundump kreac /kinetics/CaMKII_gr/basal_activity 0 0.003 0 "" white purple \
  8946 7528 0
simundump text /kinetics/CaMKII_gr/basal_activity/notes 0 \
  "This reaction represents one of the big unknowns in CaMK-II biochemistry: what maintains the basal level of phosphorylation on thr 286 ? See Hanson and Schulman Ann Rev Biochem 1992 61:559-601, specially pg 580, for review. I have not been able to find any compelling mechanism in the literature, but fortunately the level of basal activity is well documented."
call /kinetics/CaMKII_gr/basal_activity/notes LOAD \
"This reaction represents one of the big unknowns in CaMK-II biochemistry: what maintains the basal level of phosphorylation on thr 286 ? See Hanson and Schulman Ann Rev Biochem 1992 61:559-601, specially pg 580, for review. I have not been able to find any compelling mechanism in the literature, but fortunately the level of basal activity is well documented."
simundump kpool /kinetics/CaMKII_gr/PP1_active 0 5.03549861e-13 1.8001 1.8001 11.372 \
  11.372 0 0 6.3175 0 /kinetics/geometry cyan blue 7006 443 0
simundump text /kinetics/CaMKII_gr/PP1_active/notes 0 \
  "Cohen et al Meth Enz 159 390-408 is main source of info conc = 1.8 uM"
call /kinetics/CaMKII_gr/PP1_active/notes LOAD \
"Cohen et al Meth Enz 159 390-408 is main source of info conc = 1.8 uM"
simundump kenz /kinetics/CaMKII_gr/PP1_active/Deph_thr286 0 0 0 0 0 6.3175 \
  0.24956 7 1.75 0 0 "" red cyan "" 7119 657 0
simundump text /kinetics/CaMKII_gr/PP1_active/Deph_thr286/notes 0 \
  "The rates are from Stralfors et al Eur J Biochem 149 295-303\n giving Vmax = 5.7 umol/min giving k3 = 3.5/sec and\n k2 = 14. Foulkes et al Eur J Biochem 132 309-313 1983 give\n Km = 5.1 uM so k1 becomes 5.72e-6 Simonelli 1984\n (Grad Thesis, CUNY) showed that other substrates are\n about 1/10 rate of phosphorylase a, so we reduce \nk1,k2,k3 by 10 to 5.72e-7, 1.4, 0.35\nUpdated Dec 2026: Raised ...."
call /kinetics/CaMKII_gr/PP1_active/Deph_thr286/notes LOAD \
"The rates are from Stralfors et al Eur J Biochem 149 295-303" \
" giving Vmax = 5.7 umol/min giving k3 = 3.5/sec and" \
" k2 = 14. Foulkes et al Eur J Biochem 132 309-313 1983 give" \
" Km = 5.1 uM so k1 becomes 5.72e-6 Simonelli 1984" \
" (Grad Thesis, CUNY) showed that other substrates are" \
" about 1/10 rate of phosphorylase a, so we reduce " \
"k1,k2,k3 by 10 to 5.72e-7, 1.4, 0.35" \
"Updated Dec 2026: Raised rates 5x to obtain faster activation" \
"decay for CaMKII of around 20 seconds."
simundump kenz /kinetics/CaMKII_gr/PP1_active/Deph_thr305 0 0 0 0 0 6.3175 \
  0.24956 7 1.75 0 0 "" red cyan "" 7369 283 0
simundump text /kinetics/CaMKII_gr/PP1_active/Deph_thr305/notes 0 ""
call /kinetics/CaMKII_gr/PP1_active/Deph_thr305/notes LOAD \
""
simundump kenz /kinetics/CaMKII_gr/PP1_active/Deph_thr306 0 0 0 0 0 6.3175 \
  0.24956 7 1.75 0 0 "" red cyan "" 8893 908 0
simundump text /kinetics/CaMKII_gr/PP1_active/Deph_thr306/notes 0 \
  "See Cohen et al"
call /kinetics/CaMKII_gr/PP1_active/Deph_thr306/notes LOAD \
"See Cohen et al"
simundump kenz /kinetics/CaMKII_gr/PP1_active/Deph_thr286c 0 0 0 0 0 6.3175 \
  0.24956 7 1.75 0 0 "" red cyan "" 8262 112 0
simundump text /kinetics/CaMKII_gr/PP1_active/Deph_thr286c/notes 0 ""
call /kinetics/CaMKII_gr/PP1_active/Deph_thr286c/notes LOAD \
""
simundump kenz /kinetics/CaMKII_gr/PP1_active/Deph_thr286b 0 0 0 0 0 6.3175 \
  0.24956 7 1.75 0 0 "" red cyan "" 9141 281 0
simundump text /kinetics/CaMKII_gr/PP1_active/Deph_thr286b/notes 0 ""
call /kinetics/CaMKII_gr/PP1_active/Deph_thr286b/notes LOAD \
""
simundump group /kinetics/CaM_gr 0 48 black x 0 0 "" CaM_gr defaultfile.g 0 0 \
  0 4518 2717 0
simundump text /kinetics/CaM_gr/notes 0 ""
call /kinetics/CaM_gr/notes LOAD \
""
simundump kpool /kinetics/CaM_gr/CaM 0 7.032663176e-13 20 20 126.35 126.35 0 0 6.3175 0 \
  /kinetics/geometry pink 48 2426 3641 0
simundump text /kinetics/CaM_gr/CaM/notes 0 \
  "There is a LOT of this in the cell: upto 1% of total protein mass. (Alberts et al) Say 25 uM. Meyer et al Science 256 1199-1202 1992 refer to studies saying it is comparable to CaMK levels."
call /kinetics/CaM_gr/CaM/notes LOAD \
"There is a LOT of this in the cell: upto 1% of total protein mass. (Alberts et al) Say 25 uM. Meyer et al Science 256 1199-1202 1992 refer to studies saying it is comparable to CaMK levels."
simundump kreac /kinetics/CaM_gr/CaM_TR2_bind_Ca 0 1.804 72 "" white 48 3266 \
  3658 0
simundump text /kinetics/CaM_gr/CaM_TR2_bind_Ca/notes 0 \
  "Lets use the fast rate consts here. Since the rates are so different, I am not sure whether the order is relevant. These correspond to the TR2C fragment. We use the Martin et al rates here, plus the Drabicowski binding consts. All are scaled by 3X to cell temp. kf = 2e-10 kb = 72 Stemmer & Klee: K1=.9, K2=1.1. Assume 1.0uM for both. kb/kf=3.6e11. If kb=72, kf = 2e-10 (Exactly the same !)...."
call /kinetics/CaM_gr/CaM_TR2_bind_Ca/notes LOAD \
"Lets use the fast rate consts here. Since the rates are so different, I am not sure whether the order is relevant. These correspond to the TR2C fragment. We use the Martin et al rates here, plus the Drabicowski binding consts. All are scaled by 3X to cell temp. kf = 2e-10 kb = 72 Stemmer & Klee: K1=.9, K2=1.1. Assume 1.0uM for both. kb/kf=3.6e11. If kb=72, kf = 2e-10 (Exactly the same !)...."
simundump kreac /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca 0 0.56984 10 "" white 48 \
  2945 3418 0
simundump text /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca/notes 0 \
  "K3 = 21.5, K4 = 2.8. Assuming that the K4 step happens first, we get kb/kf = 2.8 uM = 1.68e6 so kf =6e-6 assuming kb = 10"
call /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca/notes LOAD \
"K3 = 21.5, K4 = 2.8. Assuming that the K4 step happens first, we get kb/kf = 2.8 uM = 1.68e6 so kf =6e-6 assuming kb = 10"
simundump kreac /kinetics/CaM_gr/CaM_Ca3_bind_Ca 0 0.073605 10 "" white 48 \
  2449 3032 0
simundump text /kinetics/CaM_gr/CaM_Ca3_bind_Ca/notes 0 \
  "Use K3 = 21.5 uM here from Stemmer and Klee table 3. kb/kf =21.5 * 6e5 so kf = 7.75e-7, kb = 10"
call /kinetics/CaM_gr/CaM_Ca3_bind_Ca/notes LOAD \
"Use K3 = 21.5 uM here from Stemmer and Klee table 3. kb/kf =21.5 * 6e5 so kf = 7.75e-7, kb = 10"
simundump kpool /kinetics/CaM_gr/CaM_TR2_Ca2 0 7.032663176e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry pink 48 4172 770 0
simundump text /kinetics/CaM_gr/CaM_TR2_Ca2/notes 0 \
  "This is the intermediate where the TR2 end (the high-affinity end) has bound the Ca but the TR1 end has not."
call /kinetics/CaM_gr/CaM_TR2_Ca2/notes LOAD \
"This is the intermediate where the TR2 end (the high-affinity end) has bound the Ca but the TR1 end has not."
simundump kpool /kinetics/CaM_gr/CaM_Ca3 0 7.032663176e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry hotpink 48 3689 399 0
simundump text /kinetics/CaM_gr/CaM_Ca3/notes 0 ""
call /kinetics/CaM_gr/CaM_Ca3/notes LOAD \
""
simundump kpool /kinetics/CaM_gr/CaM_Ca4 0 7.032663176e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry blue 48 5154 3614 0
simundump text /kinetics/CaM_gr/CaM_Ca4/notes 0 ""
call /kinetics/CaM_gr/CaM_Ca4/notes LOAD \
""
simundump kpool /kinetics/CaM_gr/Ca 0 2e-11 0.30001 0.30001 1.8953 1.8953 0 0 \
  6.3175 4 /kinetics/geometry red 48 5023 399 0
simundump text /kinetics/CaM_gr/Ca/notes 0 ""
call /kinetics/CaM_gr/Ca/notes LOAD \
""
simundump group /kinetics/IRSp53_gr 0 0 black x 0 0 "" IRSp53_gr \
  defaultfile.g 0 0 0 -84 2973 0
simundump text /kinetics/IRSp53_gr/notes 0 ""
call /kinetics/IRSp53_gr/notes LOAD \
""
simundump kpool /kinetics/IRSp53_gr/Rac_Metab 0 0.0 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry 0 0 968 3382 0
simundump text /kinetics/IRSp53_gr/Rac_Metab/notes 0 ""
call /kinetics/IRSp53_gr/Rac_Metab/notes LOAD \
""
simundump kreac /kinetics/IRSp53_gr/Rac_Metab_Reac 0 0 0 "" white 0 1140 2509 \
  0
simundump text /kinetics/IRSp53_gr/Rac_Metab_Reac/notes 0 ""
call /kinetics/IRSp53_gr/Rac_Metab_Reac/notes LOAD \
""
simundump kreac /kinetics/IRSp53_gr/Rac_Rev_Reac 0 0.5 0 "" white 0 1832 2535 \
  0
simundump text /kinetics/IRSp53_gr/Rac_Rev_Reac/notes 0 \
  "Unidirectional hydrolysis Rac_GTP -> Rac_GDP"
call /kinetics/IRSp53_gr/Rac_Rev_Reac/notes LOAD \
"Unidirectional hydrolysis Rac_GTP -> Rac_GDP"
simundump kpool /kinetics/IRSp53_gr/Rac_GTP 0 6.333333284e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry 19 0 970 1692 0
simundump text /kinetics/IRSp53_gr/Rac_GTP/notes 0 ""
call /kinetics/IRSp53_gr/Rac_GTP/notes LOAD \
""
simundump kpool /kinetics/IRSp53_gr/Tiam_inact 0 2.429744032e-13 2 2 12.635 12.635 0 0 \
  6.3175 0 /kinetics/geometry 63 0 2634 1609 0
simundump text /kinetics/IRSp53_gr/Tiam_inact/notes 0 ""
call /kinetics/IRSp53_gr/Tiam_inact/notes LOAD \
""
simundump kreac /kinetics/IRSp53_gr/Tiam_Rev_Reac 0 1 0 "" white 0 2560 1010 \
  0
simundump text /kinetics/IRSp53_gr/Tiam_Rev_Reac/notes 0 \
  "Unidirectional inactivation."
call /kinetics/IRSp53_gr/Tiam_Rev_Reac/notes LOAD \
"Unidirectional inactivation."
simundump kpool /kinetics/IRSp53_gr/Tiam1 0 2.429744032e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry 23 0 2545 517 0
simundump text /kinetics/IRSp53_gr/Tiam1/notes 0 ""
call /kinetics/IRSp53_gr/Tiam1/notes LOAD \
""
simundump kenz /kinetics/IRSp53_gr/Tiam1/Enz_Tiam 0 0 0 0 0 6.3175 0.49102 \
  200 50 0 0 "" 27 2 "" 1071 1097 0
simundump text /kinetics/IRSp53_gr/Tiam1/Enz_Tiam/notes 0 ""
call /kinetics/IRSp53_gr/Tiam1/Enz_Tiam/notes LOAD \
""
simundump kreac /kinetics/IRSp53_gr/cyt_act_reac 0 0.31658 4 "" white 0 87 \
  1407 0
simundump text /kinetics/IRSp53_gr/cyt_act_reac/notes 0 ""
call /kinetics/IRSp53_gr/cyt_act_reac/notes LOAD \
""
simundump kpool /kinetics/IRSp53_gr/Tiam_Metab 0 0.0 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry 24 0 1748 0 0
simundump text /kinetics/IRSp53_gr/Tiam_Metab/notes 0 ""
call /kinetics/IRSp53_gr/Tiam_Metab/notes LOAD \
""
simundump kpool /kinetics/IRSp53_gr/Rac_GDP 0 6.333333284e-13 2 2 12.635 12.635 0 0 \
  6.3175 0 /kinetics/geometry 0 0 1509 603 0
simundump text /kinetics/IRSp53_gr/Rac_GDP/notes 0 ""
call /kinetics/IRSp53_gr/Rac_GDP/notes LOAD \
""
simundump kreac /kinetics/IRSp53_gr/Tiam_Metab_Reac 0 0 0 "" white 0 3210 60 \
  0
simundump text /kinetics/IRSp53_gr/Tiam_Metab_Reac/notes 0 ""
call /kinetics/IRSp53_gr/Tiam_Metab_Reac/notes LOAD \
""
simundump kpool /kinetics/IRSp53_gr/IRSp53_active 0 4.118267963e-13 0 0 0 0 0 0 6.3175 0 \
  /kinetics/geometry 23 0 187 2046 0
simundump text /kinetics/IRSp53_gr/IRSp53_active/notes 0 ""
call /kinetics/IRSp53_gr/IRSp53_active/notes LOAD \
""
simundump kpool /kinetics/IRSp53_gr/IRSp53_inactive 0 4.118267963e-13 2 2 12.635 12.635 0 \
  0 6.3175 0 /kinetics/geometry 55 0 0 591 0
simundump text /kinetics/IRSp53_gr/IRSp53_inactive/notes 0 ""
call /kinetics/IRSp53_gr/IRSp53_inactive/notes LOAD \
""
simundump xgraph /graphs/conc1 0 0 99 0.001 0.999 0
simundump xgraph /graphs/conc2 0 0 100 0 1 0
simundump xplot /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_act_CaMKII.Conc 3 \
  524288 "delete_plot.w <s> <d>; edit_plot.D <w>" 0 0 0 1
simundump xplot /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_CaM_CaMKII.Conc 3 \
  524288 "delete_plot.w <s> <d>; edit_plot.D <w>" green 0 0 1
simundump xplot /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_autonomous_CaMKII.Conc 3 \
  524288 "delete_plot.w <s> <d>; edit_plot.D <w>" 63 0 0 1
simundump xgraph /moregraphs/conc3 0 0 100 0 1 0
simundump xgraph /moregraphs/conc4 0 0 100 0 1 0
simundump xcoredraw /edit/draw 0 25 25 25 25
simundump xtree /edit/draw/tree 0 \
  /kinetics/#[],/kinetics/#[]/#[],/kinetics/#[]/#[]/#[][TYPE!=proto],/kinetics/#[]/#[]/#[][TYPE!=linkinfo]/##[] \
  "edit_elm.D <v>; drag_from_edit.w <d> <S> <x> <y> <z>" auto 0.6
simundump xtext /file/notes 0 1
xtextload /file/notes \
"20 Dec 2026: Incorporated updated values into chem model definition."
addmsg /kinetics/CaMKII_gr/CaMKII_bind_CaM /kinetics/CaMKII_gr/CaMKII REAC A B 
addmsg /kinetics/CaMKII_gr/basal_activity /kinetics/CaMKII_gr/CaMKII REAC A B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr306 /kinetics/CaMKII_gr/CaMKII MM_PRD pA 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286b /kinetics/CaMKII_gr/CaMKII MM_PRD pA 
addmsg /kinetics/CaMKII_gr/CaMKII_bind_CaM /kinetics/CaMKII_gr/CaMKII_CaM REAC B A 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 /kinetics/CaMKII_gr/CaMKII_CaM REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 /kinetics/CaMKII_gr/CaMKII_CaM REAC sA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286 /kinetics/CaMKII_gr/CaMKII_CaM MM_PRD pA 
addmsg /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM REAC B A 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM MM_PRD pA 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM MM_PRD pA 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286 /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 /kinetics/CaMKII_gr/CaMKII_p_p_p MM_PRD pA 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 /kinetics/CaMKII_gr/CaMKII_p_p_p MM_PRD pA 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr305 /kinetics/CaMKII_gr/CaMKII_p_p_p REAC sA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286c /kinetics/CaMKII_gr/CaMKII_p_p_p REAC sA B 
addmsg /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM /kinetics/CaMKII_gr/CaMKII_thr286 REAC A B 
addmsg /kinetics/CaMKII_gr/basal_activity /kinetics/CaMKII_gr/CaMKII_thr286 REAC B A 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 /kinetics/CaMKII_gr/CaMKII_thr286 REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 /kinetics/CaMKII_gr/CaMKII_thr286 REAC sA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr305 /kinetics/CaMKII_gr/CaMKII_thr286 MM_PRD pA 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286b /kinetics/CaMKII_gr/CaMKII_thr286 REAC sA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr306 /kinetics/CaMKII_gr/CaMK_thr306 REAC sA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286c /kinetics/CaMKII_gr/CaMK_thr306 MM_PRD pA 
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/tot_CaM_CaMKII SUMTOTAL n nInit 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM /kinetics/CaMKII_gr/tot_CaM_CaMKII SUMTOTAL n nInit 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 /kinetics/CaMKII_gr/tot_CaM_CaMKII REAC eA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 /kinetics/CaMKII_gr/tot_CaM_CaMKII REAC eA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII REAC eA B 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 ENZYME n 
addmsg /kinetics/IRSp53_gr/Tiam_inact /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/tot_autonomous_CaMKII SUMTOTAL n nInit 
addmsg /kinetics/CaMKII_gr/CaMKII_p_p_p /kinetics/CaMKII_gr/tot_autonomous_CaMKII SUMTOTAL n nInit 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 /kinetics/CaMKII_gr/tot_autonomous_CaMKII REAC eA B 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 /kinetics/CaMKII_gr/tot_autonomous_CaMKII REAC eA B 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 ENZYME n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_act_CaMKII SUMTOTAL n nInit 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /kinetics/CaMKII_gr/tot_act_CaMKII SUMTOTAL n nInit 
addmsg /kinetics/CaM_gr/CaM_Ca4 /kinetics/CaMKII_gr/CaMKII_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII /kinetics/CaMKII_gr/CaMKII_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/CaMKII_bind_CaM PRODUCT n 
addmsg /kinetics/CaM_gr/CaM_Ca4 /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM PRODUCT n 
addmsg /kinetics/CaMKII_gr/CaMKII /kinetics/CaMKII_gr/basal_activity SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/basal_activity PRODUCT n 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286 /kinetics/CaMKII_gr/PP1_active REAC eA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr305 /kinetics/CaMKII_gr/PP1_active REAC eA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr306 /kinetics/CaMKII_gr/PP1_active REAC eA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286c /kinetics/CaMKII_gr/PP1_active REAC eA B 
addmsg /kinetics/CaMKII_gr/PP1_active/Deph_thr286b /kinetics/CaMKII_gr/PP1_active REAC eA B 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM /kinetics/CaMKII_gr/PP1_active/Deph_thr286 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/PP1_active /kinetics/CaMKII_gr/PP1_active/Deph_thr286 ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMKII_p_p_p /kinetics/CaMKII_gr/PP1_active/Deph_thr305 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/PP1_active /kinetics/CaMKII_gr/PP1_active/Deph_thr305 ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMK_thr306 /kinetics/CaMKII_gr/PP1_active/Deph_thr306 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/PP1_active /kinetics/CaMKII_gr/PP1_active/Deph_thr306 ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMKII_p_p_p /kinetics/CaMKII_gr/PP1_active/Deph_thr286c SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/PP1_active /kinetics/CaMKII_gr/PP1_active/Deph_thr286c ENZYME n 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/PP1_active/Deph_thr286b SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/PP1_active /kinetics/CaMKII_gr/PP1_active/Deph_thr286b ENZYME n 
addmsg /kinetics/CaM_gr/CaM_TR2_bind_Ca /kinetics/CaM_gr/CaM REAC A B 
addmsg /kinetics/CaM_gr/CaM /kinetics/CaM_gr/CaM_TR2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/Ca /kinetics/CaM_gr/CaM_TR2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/Ca /kinetics/CaM_gr/CaM_TR2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/CaM_TR2_Ca2 /kinetics/CaM_gr/CaM_TR2_bind_Ca PRODUCT n 
addmsg /kinetics/CaM_gr/CaM_TR2_Ca2 /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/Ca /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/CaM_Ca3 /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca PRODUCT n 
addmsg /kinetics/CaM_gr/CaM_Ca3 /kinetics/CaM_gr/CaM_Ca3_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/Ca /kinetics/CaM_gr/CaM_Ca3_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_gr/CaM_Ca4 /kinetics/CaM_gr/CaM_Ca3_bind_Ca PRODUCT n 
addmsg /kinetics/CaM_gr/CaM_TR2_bind_Ca /kinetics/CaM_gr/CaM_TR2_Ca2 REAC B A 
addmsg /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca /kinetics/CaM_gr/CaM_TR2_Ca2 REAC A B 
addmsg /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca /kinetics/CaM_gr/CaM_Ca3 REAC B A 
addmsg /kinetics/CaM_gr/CaM_Ca3_bind_Ca /kinetics/CaM_gr/CaM_Ca3 REAC A B 
addmsg /kinetics/CaMKII_gr/CaMKII_bind_CaM /kinetics/CaM_gr/CaM_Ca4 REAC A B 
addmsg /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM /kinetics/CaM_gr/CaM_Ca4 REAC A B 
addmsg /kinetics/CaM_gr/CaM_Ca3_bind_Ca /kinetics/CaM_gr/CaM_Ca4 REAC B A 
addmsg /kinetics/CaM_gr/CaM_TR2_bind_Ca /kinetics/CaM_gr/Ca REAC A B 
addmsg /kinetics/CaM_gr/CaM_TR2_bind_Ca /kinetics/CaM_gr/Ca REAC A B 
addmsg /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca /kinetics/CaM_gr/Ca REAC A B 
addmsg /kinetics/CaM_gr/CaM_Ca3_bind_Ca /kinetics/CaM_gr/Ca REAC A B 
addmsg /kinetics/IRSp53_gr/Rac_Metab_Reac /kinetics/IRSp53_gr/Rac_Metab REAC B A 
addmsg /kinetics/IRSp53_gr/Rac_GTP /kinetics/IRSp53_gr/Rac_Metab_Reac SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/Rac_Metab /kinetics/IRSp53_gr/Rac_Metab_Reac PRODUCT n 
addmsg /kinetics/IRSp53_gr/Rac_GTP /kinetics/IRSp53_gr/Rac_Rev_Reac SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/Rac_GDP /kinetics/IRSp53_gr/Rac_Rev_Reac PRODUCT n 
addmsg /kinetics/IRSp53_gr/cyt_act_reac /kinetics/IRSp53_gr/Rac_GTP REAC A B 
addmsg /kinetics/IRSp53_gr/Rac_Rev_Reac /kinetics/IRSp53_gr/Rac_GTP REAC A B 
addmsg /kinetics/IRSp53_gr/Rac_Metab_Reac /kinetics/IRSp53_gr/Rac_GTP REAC A B 
addmsg /kinetics/IRSp53_gr/Tiam1/Enz_Tiam /kinetics/IRSp53_gr/Rac_GTP MM_PRD pA 
addmsg /kinetics/IRSp53_gr/Tiam_Rev_Reac /kinetics/IRSp53_gr/Tiam_inact REAC B A 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII /kinetics/IRSp53_gr/Tiam_inact REAC sA B 
addmsg /kinetics/IRSp53_gr/Tiam1 /kinetics/IRSp53_gr/Tiam_Rev_Reac SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/Tiam_inact /kinetics/IRSp53_gr/Tiam_Rev_Reac PRODUCT n 
addmsg /kinetics/IRSp53_gr/Tiam_Rev_Reac /kinetics/IRSp53_gr/Tiam1 REAC A B 
addmsg /kinetics/IRSp53_gr/Tiam_Metab_Reac /kinetics/IRSp53_gr/Tiam1 REAC A B 
addmsg /kinetics/IRSp53_gr/Tiam1/Enz_Tiam /kinetics/IRSp53_gr/Tiam1 REAC eA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII /kinetics/IRSp53_gr/Tiam1 MM_PRD pA 
addmsg /kinetics/IRSp53_gr/Rac_GDP /kinetics/IRSp53_gr/Tiam1/Enz_Tiam SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/Tiam1 /kinetics/IRSp53_gr/Tiam1/Enz_Tiam ENZYME n 
addmsg /kinetics/IRSp53_gr/Rac_GTP /kinetics/IRSp53_gr/cyt_act_reac SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/IRSp53_inactive /kinetics/IRSp53_gr/cyt_act_reac SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/IRSp53_active /kinetics/IRSp53_gr/cyt_act_reac PRODUCT n 
addmsg /kinetics/IRSp53_gr/Tiam_Metab_Reac /kinetics/IRSp53_gr/Tiam_Metab REAC B A 
addmsg /kinetics/IRSp53_gr/Rac_Rev_Reac /kinetics/IRSp53_gr/Rac_GDP REAC B A 
addmsg /kinetics/IRSp53_gr/Tiam1/Enz_Tiam /kinetics/IRSp53_gr/Rac_GDP REAC sA B 
addmsg /kinetics/IRSp53_gr/Tiam1 /kinetics/IRSp53_gr/Tiam_Metab_Reac SUBSTRATE n 
addmsg /kinetics/IRSp53_gr/Tiam_Metab /kinetics/IRSp53_gr/Tiam_Metab_Reac PRODUCT n 
addmsg /kinetics/IRSp53_gr/cyt_act_reac /kinetics/IRSp53_gr/IRSp53_active REAC B A 
addmsg /kinetics/IRSp53_gr/cyt_act_reac /kinetics/IRSp53_gr/IRSp53_inactive REAC A B 
addmsg /kinetics/CaMKII_gr/tot_act_CaMKII /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_act_CaMKII.Conc PLOT Co *tot_act_CaMKII *0 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_CaM_CaMKII.Conc PLOT Co *tot_CaM_CaMKII *green 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_autonomous_CaMKII.Conc PLOT Co *tot_autonomous_CaMKII *63 
enddump
// End of dump

call /kinetics/CaMKII_gr/CaMKII/notes LOAD \
"Huge conc of CaMKII. In PSD it is 20-40% of protein, so we assume it is around 2.5% of protein in spine as a whole. This level is so high it is unlikely to matter much if we are off a bit. This comes to about 70 uM."
call /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM/notes LOAD \
"From Hanson and Schulman, the thr286 is responsible for autonomous activation of CaMKII."
call /kinetics/CaMKII_gr/CaMKII_p_p_p/notes LOAD \
"From Hanson and Schulman, the CaMKII does a lot of autophosphorylation just after the CaM is released. This prevents further CaM binding and renders the enzyme quite independent of Ca."
call /kinetics/CaMKII_gr/CaMKII_thr286/notes LOAD \
"I am not sure if we need to endow this one with a lot of enzs. It is likely to be a short-lived intermediate, since it will be phosphorylated further as soon as the CAM falls off."
call /kinetics/CaMKII_gr/CaMK_thr306/notes LOAD \
"This forms due to basal autophosphorylation, but I think it has to be considered as a pathway even if some CaM is floating around. In either case it will tend to block further binding of CaM, and will not display any enzyme activity. See Hanson and Schulman JBC 267:24 pp17216-17224 1992"
call /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305/notes LOAD \
"Rates from autocamtide phosphorylation, from Hanson and Schulman JBC 267:24 17216-17224 1992. Jan 1 1998: Speed up 12x to match fig 5."
call /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305/notes LOAD \
"See Hanson and Schulman again, for afterburst rates of phosph."
call /kinetics/CaMKII_gr/CaMKII_bind_CaM/notes LOAD \
"This is tricky. There is some cooperativity here arising from interactions between the subunits of the CAMKII holoenzyme. However, the stoichiometry is 1. Kb/Kf = 6e4 #/cell. Rate is fast (see Hanson et al Neuron 12 943-956 1994) so lets say kb = 10. This gives kf = 1.6667e-4 H&S AnnRev Biochem 92 give tau for dissoc as 0.2 sec at low Ca, 0.4 at high. Low Ca = 100 nM = physiol."
call /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM/notes LOAD \
"Affinity is up 1000X. Time to release is about 20 sec, so the kb is OK at 0.1 This makes Kf around 1.6666e-3"
call /kinetics/CaMKII_gr/basal_activity/notes LOAD \
"This reaction represents one of the big unknowns in CaMK-II biochemistry: what maintains the basal level of phosphorylation on thr 286 ? See Hanson and Schulman Ann Rev Biochem 1992 61:559-601, specially pg 580, for review. I have not been able to find any compelling mechanism in the literature, but fortunately the level of basal activity is well documented."
call /kinetics/CaMKII_gr/PP1_active/notes LOAD \
"Cohen et al Meth Enz 159 390-408 is main source of info conc = 1.8 uM"
call /kinetics/CaMKII_gr/PP1_active/Deph_thr286/notes LOAD \
"The rates are from Stralfors et al Eur J Biochem 149 295-303" \
" giving Vmax = 5.7 umol/min giving k3 = 3.5/sec and" \
" k2 = 14. Foulkes et al Eur J Biochem 132 309-313 1983 give" \
" Km = 5.1 uM so k1 becomes 5.72e-6 Simonelli 1984" \
" (Grad Thesis, CUNY) showed that other substrates are" \
" about 1/10 rate of phosphorylase a, so we reduce " \
"k1,k2,k3 by 10 to 5.72e-7, 1.4, 0.35" \
"Updated Dec 2026: Raised rates 5x to obtain faster activation" \
"decay for CaMKII of around 20 seconds."
call /kinetics/CaMKII_gr/PP1_active/Deph_thr306/notes LOAD \
"See Cohen et al"
call /kinetics/CaM_gr/CaM/notes LOAD \
"There is a LOT of this in the cell: upto 1% of total protein mass. (Alberts et al) Say 25 uM. Meyer et al Science 256 1199-1202 1992 refer to studies saying it is comparable to CaMK levels."
call /kinetics/CaM_gr/CaM_TR2_bind_Ca/notes LOAD \
"Lets use the fast rate consts here. Since the rates are so different, I am not sure whether the order is relevant. These correspond to the TR2C fragment. We use the Martin et al rates here, plus the Drabicowski binding consts. All are scaled by 3X to cell temp. kf = 2e-10 kb = 72 Stemmer & Klee: K1=.9, K2=1.1. Assume 1.0uM for both. kb/kf=3.6e11. If kb=72, kf = 2e-10 (Exactly the same !)...."
call /kinetics/CaM_gr/CaM_TR2_Ca2_bind_Ca/notes LOAD \
"K3 = 21.5, K4 = 2.8. Assuming that the K4 step happens first, we get kb/kf = 2.8 uM = 1.68e6 so kf =6e-6 assuming kb = 10"
call /kinetics/CaM_gr/CaM_Ca3_bind_Ca/notes LOAD \
"Use K3 = 21.5 uM here from Stemmer and Klee table 3. kb/kf =21.5 * 6e5 so kf = 7.75e-7, kb = 10"
call /kinetics/CaM_gr/CaM_TR2_Ca2/notes LOAD \
"This is the intermediate where the TR2 end (the high-affinity end) has bound the Ca but the TR1 end has not."
call /kinetics/IRSp53_gr/Rac_Rev_Reac/notes LOAD \
"Unidirectional hydrolysis Rac_GTP -> Rac_GDP"
call /kinetics/IRSp53_gr/Tiam_Rev_Reac/notes LOAD \
"Unidirectional inactivation."
complete_loading
