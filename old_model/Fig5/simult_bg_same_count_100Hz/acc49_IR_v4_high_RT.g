//genesis
// kkit Version 11 flat dumpfile

// Saved on 100
include kkit {argv 1}
FASTDT = 0.001
SIMDT = 0.001
CONTROLDT = 0.1
PLOTDT = 0.1
MAXTIME = 100
TRANSIENT_TIME = 2
VARIABLE_DT_FLAG = 0
DEFAULT_VOL = 1.0490499557314449e-20
VERSION = 11.0 
setfield /file/modpath value ~/scripts/modules
kparms

//genesis
initdump -version 3 -ignoreorphans 1
simobjdump table input output alloced step_mode stepsize x y z
simobjdump xtree path script namemode sizescale
simobjdump xcoredraw xmin xmax ymin ymax
simobjdump xtext editable
simobjdump xgraph xmin xmax ymin ymax overlay
simobjdump xplot pixflags script fg ysquish do_slope wy
simobjdump group xtree_fg_req xtree_textfg_req plotfield expanded movealone \
  link savename file version md5sum mod_save_flag x y z
simobjdump geometry size dim shape outside xtree_fg_req xtree_textfg_req x y z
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
simundump geometry /kinetics/geometry 0 1.0490499557314449e-20 3 sphere  "" white black 4 2 0
simundump group /kinetics/CaMKII_gr 0 blue green x 0 0 "" defaultfile \
  defaultfile.g 0 0 0 1 2 0
simundump kpool /kinetics/CaM_Ca4 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry blue yellow 10000 55 0
simundump kpool /kinetics/CaMKII_gr/CaMKII 0 0.0 0 0 0 442.22690917884444 0 0 6.317527273983497 0 /kinetics/geometry palegreen purple 9441 7973 0
simundump kpool /kinetics/CaMKII_gr/CaMKII_CaM 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry palegreen purple 7438 8000 0
simundump kpool /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry palegreen purple 8203 7758 0
simundump kpool /kinetics/CaMKII_gr/CaMKII_p_p_p 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry cyan purple 8229 7338 0
simundump kpool /kinetics/CaMKII_gr/CaMKII_thr286 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry red purple 6565 6921 0
simundump kpool /kinetics/CaMKII_gr/CaMK_thr306 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry palegreen purple 8254 7126 0
simundump kpool /kinetics/CaMKII_gr/tot_CaM_CaMKII 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry green purple 5410 7851 0
simundump kpool /kinetics/CaMKII_gr/tot_autonomous_CaMKII 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 63 purple 6029 6004 0
simundump kpool /kinetics/PP1_active 0 0.0 0 0 0 11.371549093170287 0 0 6.317527273983497 0 /kinetics/geometry cyan yellow 7006 443 0
simundump kpool /kinetics/CaM 0 0.0 0 0 0 126.35054547966976 0 0 6.317527273983497 0 /kinetics/geometry pink blue 2426 3641 0
simundump kpool /kinetics/CaM_Ca3 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry hotpink yellow 3689 399 0
simundump kpool /kinetics/CaM_TR2_Ca2 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry pink yellow 4172 770 0
simundump kpool /kinetics/Ca 0 0.0 0 0 0 1.895258182195047 0 0 6.317527273983497 4 /kinetics/geometry red black 5023 399 0
simundump kpool /kinetics/cytosol 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 23 black 187 2046 0
simundump kpool /kinetics/IRSp53_dimer 0 0.0 0 0 0 7.581032728780179 0 0 6.317527273983497 0 /kinetics/geometry 55 black 0 591 0
simundump kpool /kinetics/Rac_GTP 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 19 black 970 1692 0
simundump kpool /kinetics/Rac_GDP 0 0.0 0 0 0 12.635054547967002 0 0 6.317527273983497 0 /kinetics/geometry 0 black 1509 603 0
simundump kpool /kinetics/Tiam1 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 23 black 2545 517 0
simundump kpool /kinetics/Tiam_inact 0 0.0 0 0 0 12.635054547967023 0 0 6.317527273983497 0 /kinetics/geometry 63 black 2634 1609 0
simundump kpool /kinetics/Tiam_Metab 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 24 black 1748 0 0
simundump kpool /kinetics/Rac_Metab 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 0 black 968 3382 0
simundump kpool /kinetics/CaMKII_gr/tot_act_CaMKII 0 0.0 0 0 0 0.0 0 0 6.317527273983497 0 /kinetics/geometry 0 black 5649 6379 0
simundump kreac /kinetics/CaMKII_gr/CaMKII_bind_CaM 0 7.914457323501687 5.0 "" white purple 9748 7176 0
simundump kreac /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM 0 158.3214375850781 0.1 "" white purple 9635 6364 0
simundump kreac /kinetics/CaMKII_gr/basal_activity 0 0.003 0.0 "" white purple 8946 7528 0
simundump kreac /kinetics/CaM_TR2_bind_Ca 0 1.8040071121232846 72.0 "" white blue 3266 3658 0
simundump kreac /kinetics/CaM_TR2_Ca2_bind_Ca 0 0.5698432066649485 10.0 "" white blue 2945 3418 0
simundump kreac /kinetics/CaM_Ca3_bind_Ca 0 0.07360474752755583 10.0 "" white blue 2449 3032 0
simundump kreac /kinetics/cyt_act_reac 0 0.3165795592583028 4.0 "" white black 87 1407 0
simundump kreac /kinetics/Tiam_Rev_Reac 0 0.2 0.2 "" white black 2560 1010 0
simundump kreac /kinetics/Rac_Rev_Reac 0 0.2 0.2 "" white black 1832 2535 0
simundump kreac /kinetics/Rac_Metab_Reac 0 0.0 0.0 "" white black 1140 2509 0
simundump kreac /kinetics/Tiam_Metab_Reac 0 0.0 0.0 "" white black 3210 60 0
simundump kenz /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 0 0 0 0.0 0 6.317527273983497 0.03840623549243984 24.0 6.0 0 0 "" red green "" 7611 7628 0
simundump kenz /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 0 0 0 0.0 0 6.317527273983497 0.0032004905379917938 2.0 0.5 0 0 "" red green "" 8874 7914 0
simundump kenz /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 0 0 0 0.0 0 6.317527273983497 0.024930807339812303 24.0 6.0 0 0 "" red green "" 9001 6108 0
simundump kenz /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 0 0 0 0.0 0 6.317527273983497 0.0020776399942631714 2.0 0.5 0 0 "" red green "" 8963 6459 0
simundump kenz /kinetics/PP1_active/Deph_thr286 0 0 0 0.0 0 6.317527273983497 0.04991222497767885 1.4 0.35 0 0 "" red cyan "" 7119 657 0
simundump kenz /kinetics/PP1_active/Deph_thr305 0 0 0 0.0 0 6.317527273983497 0.04991222497767885 1.4 0.35 0 0 "" red cyan "" 7369 283 0
simundump kenz /kinetics/PP1_active/Deph_thr306 0 0 0 0.0 0 6.317527273983497 0.04991222497767885 1.4 0.35 0 0 "" red cyan "" 8893 908 0
simundump kenz /kinetics/PP1_active/Deph_thr286c 0 0 0 0.0 0 6.317527273983497 0.04991222497767885 1.4 0.35 0 0 "" red cyan "" 8262 112 0
simundump kenz /kinetics/PP1_active/Deph_thr286b 0 0 0 0.0 0 6.317527273983497 0.04991222497767885 1.4 0.35 0 0 "" red cyan "" 9141 281 0
simundump kenz /kinetics/Tiam1/Enz_Tiam 0 0 0 0.0 0 6.317527273983497 0.49102486557110636 200.0 50.0 0 0 "" 27 2 "" 1071 1097 0
simundump kenz /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII 0 0 0 0.0 0 6.317527273983497 0.0628511827931016 16.0 4.0 0 0 "" 27 53 "" 5680 8270 0
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/tot_CaM_CaMKII SUMTOTAL n nInit
addmsg /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM /kinetics/CaMKII_gr/tot_CaM_CaMKII SUMTOTAL n nInit
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/tot_autonomous_CaMKII SUMTOTAL n nInit
addmsg /kinetics/CaMKII_gr/CaMKII_p_p_p /kinetics/CaMKII_gr/tot_autonomous_CaMKII SUMTOTAL n nInit
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_act_CaMKII SUMTOTAL n nInit
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /kinetics/CaMKII_gr/tot_act_CaMKII SUMTOTAL n nInit
simundump xgraph /graphs/conc1 0 0 99 0.001 0.999 0
simundump xgraph /graphs/conc2 0 0 100 0 1 0
 simundump xplot /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_act_CaMKII.Conc 3 524288 \
"delete_plot.w <s> <d>; edit_plot.D <w>" black 0 0 1
simundump xplot /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_CaM_CaMKII.Conc 3 524288 \
"delete_plot.w <s> <d>; edit_plot.D <w>" purple 0 0 1
simundump xplot /graphs/conc1/model_0__kinetics_0__CaMKII_gr_0__tot_autonomous_CaMKII.Conc 3 524288 \
"delete_plot.w <s> <d>; edit_plot.D <w>" purple 0 0 1
simundump xgraph /moregraphs/conc3 0 0 100 0 1 0
simundump xgraph /moregraphs/conc4 0 0 100 0 1 0
 simundump xcoredraw /edit/draw 0 -6 4 -2 6
simundump xtree /edit/draw/tree 0 \
  /kinetics/#[],/kinetics/#[]/#[],/kinetics/#[]/#[]/#[][TYPE!=proto],/kinetics/#[]/#[]/#[][TYPE!=linkinfo]/##[] "edit_elm.D <v>; drag_from_edit.w <d> <S> <x> <y> <z>" auto 0.6
simundump xtext /file/notes 0 1
addmsg /kinetics/CaM_Ca4 /kinetics/CaMKII_gr/CaMKII_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII_bind_CaM /kinetics/CaM_Ca4 REAC A B 
addmsg /kinetics/CaMKII_gr/CaMKII /kinetics/CaMKII_gr/CaMKII_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMKII_bind_CaM /kinetics/CaMKII_gr/CaMKII REAC A B 
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/CaMKII_bind_CaM PRODUCT n 
addmsg /kinetics/CaMKII_gr/CaMKII_bind_CaM /kinetics/CaMKII_gr/CaMKII_CaM REAC B A
addmsg /kinetics/CaM_Ca4 /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM /kinetics/CaM_Ca4 REAC A B 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM /kinetics/CaMKII_gr/CaMKII_thr286 REAC A B 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM PRODUCT n 
addmsg /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM REAC B A
addmsg /kinetics/CaMKII_gr/CaMKII /kinetics/CaMKII_gr/basal_activity SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/basal_activity /kinetics/CaMKII_gr/CaMKII REAC A B 
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/basal_activity PRODUCT n 
addmsg /kinetics/CaMKII_gr/basal_activity /kinetics/CaMKII_gr/CaMKII_thr286 REAC B A
addmsg /kinetics/CaM /kinetics/CaM_TR2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_TR2_bind_Ca /kinetics/CaM REAC A B 
addmsg /kinetics/Ca /kinetics/CaM_TR2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_TR2_bind_Ca /kinetics/Ca REAC A B 
addmsg /kinetics/Ca /kinetics/CaM_TR2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_TR2_bind_Ca /kinetics/Ca REAC A B 
addmsg /kinetics/CaM_TR2_Ca2 /kinetics/CaM_TR2_bind_Ca PRODUCT n 
addmsg /kinetics/CaM_TR2_bind_Ca /kinetics/CaM_TR2_Ca2 REAC B A
addmsg /kinetics/CaM_TR2_Ca2 /kinetics/CaM_TR2_Ca2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_TR2_Ca2_bind_Ca /kinetics/CaM_TR2_Ca2 REAC A B 
addmsg /kinetics/Ca /kinetics/CaM_TR2_Ca2_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_TR2_Ca2_bind_Ca /kinetics/Ca REAC A B 
addmsg /kinetics/CaM_Ca3 /kinetics/CaM_TR2_Ca2_bind_Ca PRODUCT n 
addmsg /kinetics/CaM_TR2_Ca2_bind_Ca /kinetics/CaM_Ca3 REAC B A
addmsg /kinetics/CaM_Ca3 /kinetics/CaM_Ca3_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_Ca3_bind_Ca /kinetics/CaM_Ca3 REAC A B 
addmsg /kinetics/Ca /kinetics/CaM_Ca3_bind_Ca SUBSTRATE n 
addmsg /kinetics/CaM_Ca3_bind_Ca /kinetics/Ca REAC A B 
addmsg /kinetics/CaM_Ca4 /kinetics/CaM_Ca3_bind_Ca PRODUCT n 
addmsg /kinetics/CaM_Ca3_bind_Ca /kinetics/CaM_Ca4 REAC B A
addmsg /kinetics/Rac_GTP /kinetics/cyt_act_reac SUBSTRATE n 
addmsg /kinetics/cyt_act_reac /kinetics/Rac_GTP REAC A B 
addmsg /kinetics/IRSp53_dimer /kinetics/cyt_act_reac SUBSTRATE n 
addmsg /kinetics/cyt_act_reac /kinetics/IRSp53_dimer REAC A B 
addmsg /kinetics/cytosol /kinetics/cyt_act_reac PRODUCT n 
addmsg /kinetics/cyt_act_reac /kinetics/cytosol REAC B A
addmsg /kinetics/Tiam1 /kinetics/Tiam_Rev_Reac SUBSTRATE n 
addmsg /kinetics/Tiam_Rev_Reac /kinetics/Tiam1 REAC A B 
addmsg /kinetics/Tiam_inact /kinetics/Tiam_Rev_Reac PRODUCT n 
addmsg /kinetics/Tiam_Rev_Reac /kinetics/Tiam_inact REAC B A
addmsg /kinetics/Rac_GTP /kinetics/Rac_Rev_Reac SUBSTRATE n 
addmsg /kinetics/Rac_Rev_Reac /kinetics/Rac_GTP REAC A B 
addmsg /kinetics/Rac_GDP /kinetics/Rac_Rev_Reac PRODUCT n 
addmsg /kinetics/Rac_Rev_Reac /kinetics/Rac_GDP REAC B A
addmsg /kinetics/Rac_GTP /kinetics/Rac_Metab_Reac SUBSTRATE n 
addmsg /kinetics/Rac_Metab_Reac /kinetics/Rac_GTP REAC A B 
addmsg /kinetics/Rac_Metab /kinetics/Rac_Metab_Reac PRODUCT n 
addmsg /kinetics/Rac_Metab_Reac /kinetics/Rac_Metab REAC B A
addmsg /kinetics/Tiam1 /kinetics/Tiam_Metab_Reac SUBSTRATE n 
addmsg /kinetics/Tiam_Metab_Reac /kinetics/Tiam1 REAC A B 
addmsg /kinetics/Tiam_Metab /kinetics/Tiam_Metab_Reac PRODUCT n 
addmsg /kinetics/Tiam_Metab_Reac /kinetics/Tiam_Metab REAC B A
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 /kinetics/CaMKII_gr/CaMKII_thr286 REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 /kinetics/CaMKII_gr/CaMKII_p_p_p MM_PRD pA
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 ENZYME n
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305 /kinetics/CaMKII_gr/tot_CaM_CaMKII REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 /kinetics/CaMKII_gr/CaMKII_CaM REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM MM_PRD pA
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 ENZYME n
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_286 /kinetics/CaMKII_gr/tot_CaM_CaMKII REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 /kinetics/CaMKII_gr/CaMKII_thr286 REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 /kinetics/CaMKII_gr/CaMKII_p_p_p MM_PRD pA
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 ENZYME n
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305 /kinetics/CaMKII_gr/tot_autonomous_CaMKII REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_CaM /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 /kinetics/CaMKII_gr/CaMKII_CaM REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM MM_PRD pA
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 ENZYME n
addmsg /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_286 /kinetics/CaMKII_gr/tot_autonomous_CaMKII REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM /kinetics/PP1_active/Deph_thr286 SUBSTRATE n 
addmsg /kinetics/PP1_active/Deph_thr286 /kinetics/CaMKII_gr/CaMKII_thr286_p_CaM REAC sA B 
addmsg /kinetics/PP1_active/Deph_thr286 /kinetics/CaMKII_gr/CaMKII_CaM MM_PRD pA
addmsg /kinetics/PP1_active /kinetics/PP1_active/Deph_thr286 ENZYME n
addmsg /kinetics/PP1_active/Deph_thr286 /kinetics/PP1_active REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_p_p_p /kinetics/PP1_active/Deph_thr305 SUBSTRATE n 
addmsg /kinetics/PP1_active/Deph_thr305 /kinetics/CaMKII_gr/CaMKII_p_p_p REAC sA B 
addmsg /kinetics/PP1_active/Deph_thr305 /kinetics/CaMKII_gr/CaMKII_thr286 MM_PRD pA
addmsg /kinetics/PP1_active /kinetics/PP1_active/Deph_thr305 ENZYME n
addmsg /kinetics/PP1_active/Deph_thr305 /kinetics/PP1_active REAC eA B
addmsg /kinetics/CaMKII_gr/CaMK_thr306 /kinetics/PP1_active/Deph_thr306 SUBSTRATE n 
addmsg /kinetics/PP1_active/Deph_thr306 /kinetics/CaMKII_gr/CaMK_thr306 REAC sA B 
addmsg /kinetics/PP1_active/Deph_thr306 /kinetics/CaMKII_gr/CaMKII MM_PRD pA
addmsg /kinetics/PP1_active /kinetics/PP1_active/Deph_thr306 ENZYME n
addmsg /kinetics/PP1_active/Deph_thr306 /kinetics/PP1_active REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_p_p_p /kinetics/PP1_active/Deph_thr286c SUBSTRATE n 
addmsg /kinetics/PP1_active/Deph_thr286c /kinetics/CaMKII_gr/CaMKII_p_p_p REAC sA B 
addmsg /kinetics/PP1_active/Deph_thr286c /kinetics/CaMKII_gr/CaMK_thr306 MM_PRD pA
addmsg /kinetics/PP1_active /kinetics/PP1_active/Deph_thr286c ENZYME n
addmsg /kinetics/PP1_active/Deph_thr286c /kinetics/PP1_active REAC eA B
addmsg /kinetics/CaMKII_gr/CaMKII_thr286 /kinetics/PP1_active/Deph_thr286b SUBSTRATE n 
addmsg /kinetics/PP1_active/Deph_thr286b /kinetics/CaMKII_gr/CaMKII_thr286 REAC sA B 
addmsg /kinetics/PP1_active/Deph_thr286b /kinetics/CaMKII_gr/CaMKII MM_PRD pA
addmsg /kinetics/PP1_active /kinetics/PP1_active/Deph_thr286b ENZYME n
addmsg /kinetics/PP1_active/Deph_thr286b /kinetics/PP1_active REAC eA B
addmsg /kinetics/Rac_GDP /kinetics/Tiam1/Enz_Tiam SUBSTRATE n 
addmsg /kinetics/Tiam1/Enz_Tiam /kinetics/Rac_GDP REAC sA B 
addmsg /kinetics/Tiam1/Enz_Tiam /kinetics/Rac_GTP MM_PRD pA
addmsg /kinetics/Tiam1 /kinetics/Tiam1/Enz_Tiam ENZYME n
addmsg /kinetics/Tiam1/Enz_Tiam /kinetics/Tiam1 REAC eA B
addmsg /kinetics/Tiam_inact /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII SUBSTRATE n 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII /kinetics/Tiam_inact REAC sA B 
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII /kinetics/Tiam1 MM_PRD pA
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII ENZYME n
addmsg /kinetics/CaMKII_gr/tot_CaM_CaMKII/Enz_tot_CaM_CaMKII /kinetics/CaMKII_gr/tot_CaM_CaMKII REAC eA B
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
call /kinetics/PP1_active/notes LOAD \
"Cohen et al Meth Enz 159 390-408 is main source of info conc = 1.8 uM"
call /kinetics/CaM/notes LOAD \
"There is a LOT of this in the cell: upto 1% of total protein mass. (Alberts et al) Say 25 uM. Meyer et al Science 256 1199-1202 1992 refer to studies saying it is comparable to CaMK levels."
call /kinetics/CaM_TR2_Ca2/notes LOAD \
"This is the intermediate where the TR2 end (the high-affinity end) has bound the Ca but the TR1 end has not."
call /kinetics/CaMKII_gr/CaMKII_bind_CaM/notes LOAD \
"This is tricky. There is some cooperativity here arising from interactions between the subunits of the CAMKII holoenzyme. However, the stoichiometry is 1. Kb/Kf = 6e4 #/cell. Rate is fast (see Hanson et al Neuron 12 943-956 1994) so lets say kb = 10. This gives kf = 1.6667e-4 H&S AnnRev Biochem 92 give tau for dissoc as 0.2 sec at low Ca, 0.4 at high. Low Ca = 100 nM = physiol."
call /kinetics/CaMKII_gr/CaMK_thr286_bind_CaM/notes LOAD \
"Affinity is up 1000X. Time to release is about 20 sec, so the kb is OK at 0.1 This makes Kf around 1.6666e-3"
call /kinetics/CaMKII_gr/basal_activity/notes LOAD \
"This reaction represents one of the big unknowns in CaMK-II biochemistry: what maintains the basal level of phosphorylation on thr 286 ? See Hanson and Schulman Ann Rev Biochem 1992 61:559-601, specially pg 580, for review. I have not been able to find any compelling mechanism in the literature, but fortunately the level of basal activity is well documented."
call /kinetics/CaM_TR2_bind_Ca/notes LOAD \
"Lets use the fast rate consts here. Since the rates are so different, I am not sure whether the order is relevant. These correspond to the TR2C fragment. We use the Martin et al rates here, plus the Drabicowski binding consts. All are scaled by 3X to cell temp. kf = 2e-10 kb = 72 Stemmer & Klee: K1=.9, K2=1.1. Assume 1.0uM for both. kb/kf=3.6e11. If kb=72, kf = 2e-10 (Exactly the same !)...."
call /kinetics/CaM_TR2_Ca2_bind_Ca/notes LOAD \
"K3 = 21.5, K4 = 2.8. Assuming that the K4 step happens first, we get kb/kf = 2.8 uM = 1.68e6 so kf =6e-6 assuming kb = 10"
call /kinetics/CaM_Ca3_bind_Ca/notes LOAD \
"Use K3 = 21.5 uM here from Stemmer and Klee table 3. kb/kf =21.5 * 6e5 so kf = 7.75e-7, kb = 10"
call /kinetics/CaMKII_gr/tot_CaM_CaMKII/CaM_act_305/notes LOAD \
"Rates from autocamtide phosphorylation, from Hanson and Schulman JBC 267:24 17216-17224 1992. Jan 1 1998: Speed up 12x to match fig 5."
call /kinetics/CaMKII_gr/tot_autonomous_CaMKII/auton_305/notes LOAD \
"See Hanson and Schulman again, for afterburst rates of phosph."
call /kinetics/PP1_active/Deph_thr286/notes LOAD \
"The rates are from Stralfors et al Eur J Biochem 149 295-303 giving Vmax = 5.7 umol/min giving k3 = 3.5/sec and k2 = 14. Foulkes et al Eur J Biochem 132 309-313 1983 give Km = 5.1 uM so k1 becomes 5.72e-6 Simonelli 1984 (Grad Thesis, CUNY) showed that other substrates are about 1/10 rate of phosphorylase a, so we reduce k1,k2,k3 by 10 to 5.72e-7, 1.4, 0.35"
call /kinetics/PP1_active/Deph_thr306/notes LOAD \
"See Cohen et al"
complete_loading
