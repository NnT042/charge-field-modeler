@echo off
rem minutes=8
rem doc 15.82: field with no bodies, does it keep a direction by itself
set CFM_PAUSE_FILE=C:\cfm\pause\cfm_pause
set CFM_C_DT=0.06
set CFM_F_RD=6
set CFM_C_LAMBDA=0.3
set CFM_C_H=0.25
set CFM_P_MIX=1,1,1,1
set CFM_P_INNER=random
set CFM_P_SIZE=1
set CFM_P_MASS=1
set CFM_P_PREFILL=1
set CFM_P_NORM=masspath
set CFM_P_CELLS=1
set CFM_C_SEED=1
set CFM_P_TIME=100
set CFM_P_PINSPIN=scale
set CFM_P_SNAP=10
C:\cfm\cfm84.exe --exact gpu::dsmc::shell_gates::report_photon_mix_profile --ignored --nocapture > C:\cfm\out\q82_2_open_scale_s1.txt 2>&1
exit /b %ERRORLEVEL%
