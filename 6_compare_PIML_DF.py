import os 
import numpy as np 
import matplotlib.pyplot as plt 
from su2dataminer.config import Config_FGM
from su2dataminer.manifold import Train_FGM_PINN
from enum import Enum,auto
from sklearn.preprocessing import StandardScaler
# Quantities to compare:
# Full domain:
# dTdh = 1/cp 
# dMdh = 0.0 
# dBetapvdh = 0.0
# dBetaZdh = 0.0
# dBetah2dh = 1 - betah1/cp 

# Chemical equilibrium:
#dppvdh = 0.0
#dppvdz + dpvdz * dppvdpv = 0.0
#dBetapvdz + dpvdz * dBetapvdpv = dBetapvdz

N=4
plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.cubehelix(np.linspace(0,1,N)))
colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
color_ref = colors[0]
color_DF = colors[1]
color_PI = colors[2]

full_file = "fluid_data_full.csv"
with open(full_file,'r') as fid:
    vars = fid.readline().strip().split(',')
D_full = np.loadtxt(full_file, delimiter=',',skiprows=1)
CV_full = D_full[:, :3]
scaler = StandardScaler()
scaler.fit(D_full)

delta_cv = 1e-5*(np.max(CV_full,axis=0) - np.min(CV_full,axis=0))

boundary_file = "boundary_data_full.csv"
B_full = np.loadtxt(boundary_file,delimiter=',',skiprows=1)
CV_boundary = B_full[:, :3]

scale_CV = scaler.scale_[:3]
scale_D = scaler.scale_

class GroupVars(Enum):
    Temperature=0
    MolarWeightMix=auto()
    DiffusionCoefficient=auto()
    Conductivity=auto()
    ViscosityDyn=auto()
    Beta_ProgVar=auto()
    Beta_Enth=auto()
    Beta_Enth_Thermal=auto()
    Beta_MixFrac=auto()
    ProdRateTot_PV=auto()
    Cp=auto()

config_PINN = Config_FGM("su2dm_config_PIML.cfg")
config_DF = Config_FGM("su2dm_config_DF.cfg")


def PredictThermoChemicalVars(CV_in):
    pred_PIML = np.zeros([len(CV_in), 11])
    pred_DF = np.zeros([len(CV_in), 11])
    
    for iGroup in range(11):

        MLP_PINN = Train_FGM_PINN(config_PINN, iGroup)
        w, b = config_PINN.GetWeightsBiases(iGroup)
        MLP_PINN.SetWeightsBiases(w, b)
        MLP_PINN.SetActivationFunction("swish")
        MLP_PINN.InitializeWeights_and_Biases()
        MLP_PINN.Preprocessing()


        MLP_DF = Train_FGM_PINN(config_DF, iGroup)
        w, b = config_DF.GetWeightsBiases(iGroup)
        MLP_DF.SetWeightsBiases(w, b)
        MLP_DF.SetActivationFunction("swish")
        MLP_DF.InitializeWeights_and_Biases()
        MLP_DF.Preprocessing()

        pred_PIML[:, iGroup] = MLP_PINN.EvaluateMLP(CV_in)[:,0]
        pred_DF[:, iGroup] = MLP_DF.EvaluateMLP(CV_in)[:, 0]
    return pred_PIML, pred_DF 

def mean_square_error(jac_ref, jac_pred):
    return np.average(np.power(jac_pred - jac_ref,2),axis=0)

CV_comp = CV_boundary.copy()
D_comp = B_full.copy()

# Calculate analytical derivatives of the progress variable w.r.t. the mixture fraction in chemical equilibrium.

config_PINN.gas.set_mixture_fraction(0.0, config_PINN.GetFuelString(), config_PINN.GetOxidizerString())
Y_oxidizer = config_PINN.gas.Y.copy() 
config_PINN.gas.set_mixture_fraction(1.0, config_PINN.GetFuelString(), config_PINN.GetOxidizerString())
Y_fuel = config_PINN.gas.Y.copy()
config_PINN.gas.set_equivalence_ratio(1.0, config_PINN.GetFuelString(), config_PINN.GetOxidizerString())
z_stoch = config_PINN.gas.mixture_fraction(config_PINN.GetFuelString(), config_PINN.GetOxidizerString())
config_PINN.gas.TP = config_PINN.GetUnbTempBounds()[1], 101325
config_PINN.gas.equilibrate("TP")
Y_stoch = config_PINN.gas.Y.copy()

z_i = config_PINN.GetMixtureFractionCoefficients()
z_c = config_PINN.GetMixtureFractionCoeff_Carrier()
Le_sp = config_PINN.GetConstSpecieLewisNumbers()
beta_z_fuel = 0
beta_z_oxidizer = 0
beta_z_stoch = 0
beta_pv_fuel = 0
beta_pv_oxidizer = 0
beta_pv_stoch = 0
for iSp in range(config_PINN.gas.n_species):
    beta_z_fuel += (z_i[iSp] - z_c)*Y_fuel[iSp]/Le_sp[iSp]
    beta_z_oxidizer += (z_i[iSp] - z_c)*Y_oxidizer[iSp]/Le_sp[iSp]
    beta_z_stoch += (z_i[iSp] - z_c)*Y_stoch[iSp]/Le_sp[iSp]
pv_sp, pv_w = config_PINN.GetProgressVariableSpecies(), config_PINN.GetProgressVariableWeights()
pv_fuel = 0.0
pv_oxidizer = 0.0
pv_stoch = 0.0
for sp, w in zip(pv_sp, pv_w):
    beta_pv_fuel += w*Y_fuel[config_PINN.gas.species_index(sp)]/Le_sp[config_PINN.gas.species_index(sp)]
    beta_pv_oxidizer += w*Y_oxidizer[config_PINN.gas.species_index(sp)]/Le_sp[config_PINN.gas.species_index(sp)]
    beta_pv_stoch += w*Y_stoch[config_PINN.gas.species_index(sp)]/Le_sp[config_PINN.gas.species_index(sp)]
    pv_fuel+= w*Y_fuel[config_PINN.gas.species_index(sp)]
    pv_oxidizer+= w*Y_oxidizer[config_PINN.gas.species_index(sp)]
    pv_stoch+= w*Y_stoch[config_PINN.gas.species_index(sp)]

dpv_dz_unb = (pv_fuel - pv_oxidizer)
dpv_dz_b_lean = (pv_stoch - pv_oxidizer) / (z_stoch - 0.0)
dpv_dz_b_rich = (pv_fuel - pv_stoch) / (1.0 - z_stoch)

dBetapv_dz_unb = (beta_pv_fuel - beta_pv_oxidizer)
dBetapv_dz_b_lean = (beta_pv_stoch - beta_pv_oxidizer) / (z_stoch - 0.0)
dBetapv_dz_b_rich = (beta_pv_fuel - beta_pv_stoch) / (1.0 - z_stoch)

dBetaz_dz_unb = (beta_z_fuel - beta_z_oxidizer)
dBetaz_dz_b_lean = (beta_z_stoch - beta_z_oxidizer) / (z_stoch - 0.0)
dBetaz_dz_b_rich = (beta_z_fuel - beta_z_stoch) / (1.0 - z_stoch)

t_Beta_pv = np.zeros(len(CV_comp))
t_Beta_z = np.zeros(len(CV_comp))
dpv_dz = np.zeros(len(CV_comp))
is_unb = np.zeros(len(CV_comp),dtype=bool)

for i in range(len(CV_comp)):
    val_z = CV_comp[i, 2]
    config_PINN.gas.set_mixture_fraction(min(max(val_z,0.0), 1.0), config_PINN.GetFuelString(), config_PINN.GetOxidizerString())
    val_phi = config_PINN.gas.equivalence_ratio(config_PINN.GetFuelString(), config_PINN.GetOxidizerString())
    rich = val_phi >= 1.0

    Y_unb = config_PINN.gas.Y 
    pv_unb = config_PINN.ComputeProgressVariable(variables=None, flamelet_data=None, Y_flamelet=Y_unb[:,np.newaxis])[0]
    val_pv = CV_comp[i, 0]
    burnt = val_pv > (pv_unb + 1e-3)

    if burnt:
        if rich:
            t_Beta_pv[i] = dBetapv_dz_b_rich
            t_Beta_z[i] = dBetaz_dz_b_rich
            dpv_dz[i] = dpv_dz_b_rich
        else:
            t_Beta_pv[i] = dBetapv_dz_b_lean
            t_Beta_z[i] = dBetaz_dz_b_lean
            dpv_dz[i] = dpv_dz_b_lean
    else:
        t_Beta_pv[i] = dBetapv_dz_unb
        t_Beta_z[i] = dBetaz_dz_unb
        dpv_dz[i] = dpv_dz_unb
        is_unb[i] = True

# Evaluate thermochemical state and derivatives with central finite-differences

pred_PIML_full, pred_DF_full = PredictThermoChemicalVars(CV_full)
state_ref_full = D_full[:, [vars.index(s.name) for s in GroupVars]]
scale_vals = scale_D[[vars.index(s.name) for s in GroupVars]]
res_full_PIML = mean_square_error(state_ref_full/scale_vals, pred_PIML_full/scale_vals)
res_full_DF = mean_square_error(state_ref_full/scale_vals, pred_DF_full/scale_vals)

fig_bar, axs_bar = plt.subplots(ncols=1,nrows=2,figsize=[12,10])

res_PIML = []
res_DF = []
x_labels = []
PI_groups = [GroupVars.Temperature,GroupVars.MolarWeightMix,GroupVars.Beta_ProgVar,GroupVars.Beta_MixFrac,GroupVars.Beta_Enth,GroupVars.ProdRateTot_PV]
x_range = np.array([s for s in range(len(PI_groups))])
w = 0.7
w_bar = w / (2)
rms_PIML_for_plot = res_full_PIML[[p.value for p in PI_groups]]
rms_DF_for_plot = res_full_DF[[p.value for p in PI_groups]]

axs_bar[0].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=rms_DF_for_plot,width=w_bar,color=color_DF,zorder=3)
axs_bar[0].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=rms_PIML_for_plot,width=w_bar,color=color_PI,zorder=3)
axs_bar[0].set_yscale('log')
axs_bar[0].grid(which='both')
axs_bar[0].set_xticks(x_range)
axs_bar[0].set_xticklabels([p.name for p in PI_groups])
axs_bar[0].set_ylabel("RMSE full",fontsize=20)
axs_bar[0].tick_params(which='both',labelsize=20)
axs_bar[0].set_title("Thermochemical variables with DF and PIML",fontsize=20)

# FD derivatives w.r.t. enthalpy
CV_p_h = CV_comp.copy()
CV_m_h = CV_comp.copy()
CV_p_h[:, 1] += delta_cv[1]
CV_m_h[:, 1] -= delta_cv[1]
pred_PIML_p_h, pred_DF_p_h = PredictThermoChemicalVars(CV_p_h)
pred_PIML_m_h, pred_DF_m_h = PredictThermoChemicalVars(CV_m_h)
dstate_dh_PIML = (pred_PIML_p_h - pred_PIML_m_h)/(2*delta_cv[1])
dstate_dh_DF = (pred_DF_p_h - pred_DF_m_h)/(2*delta_cv[1])

# FD derivatives w.r.t. progress variable and mixture fraction
CV_p_pv = CV_comp.copy()
CV_p_z = CV_comp.copy()
CV_m_pv = CV_comp.copy()
CV_m_z = CV_comp.copy()
CV_p_pv[:, 0] += delta_cv[0]
CV_p_z[:, 2] += delta_cv[2]
CV_m_pv[:, 0] -= delta_cv[0]
CV_m_z[:, 2] -= delta_cv[2]

pred_PIML_b_p_pv, pred_DF_b_p_pv = PredictThermoChemicalVars(CV_p_pv)
pred_PIML_b_m_pv, pred_DF_b_m_pv = PredictThermoChemicalVars(CV_m_pv)
pred_PIML_b_p_z, pred_DF_b_p_z = PredictThermoChemicalVars(CV_p_z)
pred_PIML_b_m_z, pred_DF_b_m_z = PredictThermoChemicalVars(CV_m_z)
dstate_dpv_PIML = (pred_PIML_b_p_pv - pred_PIML_b_m_pv) / (2*delta_cv[0])
dstate_dpv_DF = (pred_DF_b_p_pv - pred_DF_b_m_pv) / (2*delta_cv[0])
dstate_dz_PIML = (pred_PIML_b_p_z - pred_PIML_b_m_z) / (2*delta_cv[2])
dstate_dz_DF = (pred_DF_b_p_z - pred_DF_b_m_z) / (2*delta_cv[2])

jac_PIML_h = dstate_dh_PIML
jac_DF_h = dstate_dh_DF
jac_PIML_pvz = dstate_dz_PIML + dstate_dpv_PIML * dpv_dz[:,np.newaxis]
jac_DF_pvz = dstate_dz_DF + dstate_dpv_DF * dpv_dz[:,np.newaxis]

# Evaluate thermochemical relations

# Temperature-enthalpy
group = GroupVars.Temperature
jac_ref = 1.0 / D_comp[:, vars.index("Cp")]
jac_pred_PIML = jac_PIML_h[:, group.value]
jac_pred_DF = jac_DF_h[:, group.value]

scale_fac = scale_D[vars.index(group.name)] / scale_CV[1]
res_PIML_T = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_T = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_T)
res_DF.append(res_DF_T)
x_labels.append("dTdh")

print("RMSE Temperature (PIML): %.4e, (DF): %.4e" % (res_full_PIML[group.value], res_full_DF[group.value]))
print("RMSE Temperature Jacobian (PIML): %.4e, (DF): %.4e" % (res_PIML_T, res_DF_T))


# Molar mass-enthalpy
group = GroupVars.MolarWeightMix
jac_ref = np.zeros(len(D_comp))
jac_pred_PIML = jac_PIML_h[:, group.value]
jac_pred_DF = jac_DF_h[:, group.value]
# axs[0,1].plot(jac_ref, jac_pred_DF, 'r.')
# axs[0,1].plot(jac_ref, jac_pred_PIML, 'b.')
scale_fac = scale_D[vars.index(group.name)] / scale_CV[1]
res_PIML_M = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_M = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_M)
res_DF.append(res_DF_M)
x_labels.append("dMdh")
print("RMSE Molar mass (PIML): %.4e, (DF): %.4e" % (res_full_PIML[group.value], res_full_DF[group.value]))
print("RMSE Molar mass Jacobian (PIML): %.4e, (DF): %.4e" % (res_PIML_M, res_DF_M))

# Beta pv-enthalpy
group = GroupVars.Beta_ProgVar
jac_ref = np.zeros(len(D_comp))
jac_pred_PIML = jac_PIML_h[:, group.value]
jac_pred_DF = jac_DF_h[:, group.value]
# axs[0,2].plot(jac_ref, jac_pred_DF, 'r.')
# axs[0,2].plot(jac_ref, jac_pred_PIML, 'b.')
scale_fac = scale_D[vars.index(group.name)] / scale_CV[1]
res_PIML_Betapv = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_Betapv = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_Betapv)
res_DF.append(res_DF_Betapv)
x_labels.append("dBpvdh")
print("RMSE Beta pv (PIML): %.4e, (DF): %.4e" % (res_full_PIML[group.value], res_full_DF[group.value]))
print("RMSE Beta pv Jacobian (h) (PIML): %.4e, (DF): %.4e" % (res_PIML_Betapv, res_DF_Betapv))

# Beta pv-pvz
jac_ref = t_Beta_pv 
jac_pred_PIML = jac_PIML_pvz[:, group.value]
jac_pred_DF = jac_DF_pvz[:, group.value]
scale_fac = scale_D[vars.index(group.name)] / scale_CV[2]
res_PIML_Betapv = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_Betapv = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_Betapv)
res_DF.append(res_DF_Betapv)
x_labels.append("dBpvdpvz")
print("RMSE Beta pv Jacobian (pv-z) (PIML): %.4e, (DF): %.4e" % (res_PIML_Betapv, res_DF_Betapv))

# Beta Z-enthalpy
group = GroupVars.Beta_MixFrac
jac_ref = np.zeros(len(D_comp))
jac_pred_PIML = dstate_dh_PIML[:, group.value]
jac_pred_DF = dstate_dh_DF[:, group.value]
# axs[1,0].plot(jac_ref, jac_pred_DF, 'r.')
# axs[1,0].plot(jac_ref, jac_pred_PIML, 'b.')
scale_fac = scale_D[vars.index(group.name)] / scale_CV[1]
res_PIML_Betaz = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_Betaz = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_Betaz)
res_DF.append(res_DF_Betaz)
x_labels.append("dBzdh")
print("RMSE Beta z (PIML): %.4e, (DF): %.4e" % (res_full_PIML[group.value], res_full_DF[group.value]))
print("RMSE Beta z Jacobian (PIML): %.4e, (DF): %.4e" % (res_PIML_Betaz, res_DF_Betaz))


# Beta Z-pvz
jac_ref = t_Beta_z 
jac_pred_PIML = jac_PIML_pvz[:, group.value]
jac_pred_DF = jac_DF_pvz[:, group.value]
scale_fac = scale_D[vars.index(group.name)] / scale_CV[2]
res_PIML_Betaz = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_Betaz = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_Betaz)
res_DF.append(res_DF_Betaz)
x_labels.append("dBzdpvz")
print("RMSE Beta z Jacobian (pv-z) (PIML): %.4e, (DF): %.4e" % (res_PIML_Betaz, res_DF_Betaz))

# Beta enthalpy 
group = GroupVars.Beta_Enth
jac_ref = 1 - D_comp[:, vars.index("Beta_Enth_Thermal")] /D_comp[:, vars.index("Cp")]
jac_pred_PIML = dstate_dh_PIML[:, group.value]
jac_pred_DF = dstate_dh_DF[:, group.value]
# axs[1,1].plot(jac_ref, jac_pred_DF, 'r.')
# axs[1,1].plot(jac_ref, jac_pred_PIML, 'b.')
# axs[1,1].plot([min(jac_ref), max(jac_ref)], [min(jac_ref), max(jac_ref)],'k')
scale_fac = scale_D[vars.index(group.name)] / scale_CV[1]
res_PIML_Betah2 = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_Betah2 = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_Betah2)
res_DF.append(res_DF_Betah2)
x_labels.append("dBh2dh")
print("RMSE Beta h2 (PIML): %.4e, (DF): %.4e" % (res_full_PIML[group.value], res_full_DF[group.value]))
print("RMSE Beta h2 Jacobian (PIML): %.4e, (DF): %.4e" % (res_PIML_Betah2, res_DF_Betah2))

# PV source term-h
group = GroupVars.ProdRateTot_PV
jac_ref = np.zeros(len(CV_comp))
jac_pred_PIML = dstate_dh_PIML[:, group.value]
jac_pred_DF = dstate_dh_DF[:, group.value]
# axs[1,1].plot(jac_ref, jac_pred_DF, 'r.')
# axs[1,1].plot(jac_ref, jac_pred_PIML, 'b.')
# axs[1,1].plot([min(jac_ref), max(jac_ref)], [min(jac_ref), max(jac_ref)],'k')
scale_fac = scale_D[vars.index(group.name)] / scale_CV[1]
res_PIML_ppv = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_ppv = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_ppv)
res_DF.append(res_DF_ppv)
x_labels.append("dppvdh")
print("RMSE ppv (PIML): %.4e, (DF): %.4e" % (res_full_PIML[group.value], res_full_DF[group.value]))
print("RMSE ppv Jacobian (PIML): %.4e, (DF): %.4e" % (res_PIML_ppv, res_DF_ppv))


# PV source term-pvz

jac_ref = np.zeros(len(CV_comp))
jac_pred_PIML = jac_PIML_pvz[:, group.value]
jac_pred_DF = jac_DF_pvz[:, group.value]
scale_fac = scale_D[vars.index(group.name)] / scale_CV[2]
res_PIML_ppv = mean_square_error(jac_ref/scale_fac, jac_pred_PIML/scale_fac)
res_DF_ppv = mean_square_error(jac_ref/scale_fac, jac_pred_DF/scale_fac)
res_PIML.append(res_PIML_ppv)
res_DF.append(res_DF_ppv)
x_labels.append("dppvdpvz")
print("RMSE ppv Jacobian (pv-z) (PIML): %.4e, (DF): %.4e" % (res_PIML_ppv, res_DF_ppv))

ylim_acc = axs_bar[0].get_ylim()


x_range = np.array([s for s in range(len(x_labels))])
axs_bar[1].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=res_DF,width=w_bar,color=color_DF,zorder=3,label='DF')
axs_bar[1].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=res_PIML,width=w_bar,color=color_PI,zorder=3,label='PIML')
axs_bar[1].set_yscale('log')
axs_bar[1].grid(which='both')
axs_bar[1].set_xticks(x_range)
axs_bar[1].set_xticklabels(x_labels)
axs_bar[1].set_ylabel("RMSE Jac",fontsize=20)
axs_bar[1].tick_params(which='both',labelsize=20)
axs_bar[1].legend(fontsize=20,ncols=N,loc="upper center",bbox_to_anchor=[0.5, -0.17],fancybox=True,shadow=True)
ylim_const = axs_bar[1].get_ylim()

axs_bar[0].set_ylim(min(ylim_acc[0], ylim_const[0]), max(ylim_acc[1],ylim_const[1]))
axs_bar[1].set_ylim(min(ylim_acc[0], ylim_const[0]), max(ylim_acc[1],ylim_const[1]))

fig_bar.savefig("Images/accuracy_comparison.eps",format='eps',bbox_inches='tight')

plt.show()