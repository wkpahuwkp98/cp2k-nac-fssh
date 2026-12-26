from PYXAID import *
import os

params = {}

rt = os.getcwd()
params["Ham_re_prefix"] = rt+"/res/0_Ham_"
params["Ham_re_suffix"] = "_re"
params["Ham_im_prefix"] = rt+"/res/0_Ham_"
params["Ham_im_suffix"] = "_im"
params["Hprime_x_prefix"] = rt + "/res/0_Hprime_"
params["Hprime_x_suffix"] = "x_re"
params["Hprime_y_prefix"] = rt + "/res/0_Hprime_"
params["Hprime_y_suffix"] = "y_re"
params["Hprime_z_prefix"] = rt + "/res/0_Hprime_"
params["Hprime_z_suffix"] = "z_re"
params["energy_units"] = "Ry"

params["scratch_dir"] =  os.getcwd()+"/out"

params["read_couplings"] = "online"

params["runtype"] = "namd"

params["decoherence"] = 1

params["is_field"] = 0

params["elec_dt"] = 1.0
params["nucl_dt"] = 1.0

params["integrator"] = 2

params["namdtime"] = 100000
params["Ham_size"] = 4000
params["num_sh_traj"] = 500
params["boltz_flag"] = 1
params["Temp"] = 300.0
params["alp_bet"] = 0

params["debug_flag"] = 0

params["field_dir"] = "xyz"
params["field_protocol"] = 1
params["field_Tm"] = 25.0
params["field_T"] = 25.0
params["field_freq"] = 3.0
params["field_freq_units"] = "eV"
params["field_fluence"] = 1.0

params["active_space"] = [10,11]

params["states"] = []

params["states"].append(["GS",[10],0.00])
params["states"].append(["S1",[11],0.00])

nmicrost = len(params["states"])
ic = []
i = 0
while i< 1000:
    j = nmicrost-1
    while j<nmicrost:
        ic.append([4*i,j])
        j = j + 1
    i = i + 1

params["iconds"] = ic

print(params)
pyxaid_core.info().version()
pyxaid_core.namd(params)

Nstates = len(params["states"])
inp_dir = os.getcwd()+"/out"

opt = 12

MS = []
for i in range(0,Nstates):
    MS.append([i])

res_dir = os.getcwd()+"/macro"

average.average(params["namdtime"],Nstates,params["iconds"],opt,MS,inp_dir,res_dir)
