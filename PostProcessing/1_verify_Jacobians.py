import numpy as np 
import os
import matplotlib.pyplot as plt 
from tqdm import tqdm
from enum import Enum, auto
import cantera as ct
from su2dataminer.config import Config_FGM 
N=4
plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.cubehelix(np.linspace(0,1,N)))
colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
color_ref = colors[0]
color_DF = colors[1]
color_PI = colors[2]

c = Config_FGM("../su2dm_config_PIML.cfg")


# Calculate analytical derivatives of the progress variable w.r.t. the mixture fraction in chemical equilibrium.

c.gas.set_mixture_fraction(0.0, c.GetFuelString(), c.GetOxidizerString())
Y_oxidizer = c.gas.Y.copy() 
c.gas.set_mixture_fraction(1.0, c.GetFuelString(), c.GetOxidizerString())
Y_fuel = c.gas.Y.copy()
c.gas.set_equivalence_ratio(1.0, c.GetFuelString(), c.GetOxidizerString())
z_stoch = c.gas.mixture_fraction(c.GetFuelString(), c.GetOxidizerString())
c.gas.TP = c.GetUnbTempBounds()[0], 101325
c.gas.equilibrate("TP")
Y_stoch = c.gas.Y.copy()

z_i = c.GetMixtureFractionCoefficients()
z_c = c.GetMixtureFractionCoeff_Carrier()
Le_sp = c.GetConstSpecieLewisNumbers()
beta_z_fuel = 0
beta_z_oxidizer = 0
beta_z_stoch = 0
beta_pv_fuel = 0
beta_pv_oxidizer = 0
beta_pv_stoch = 0
for iSp in range(c.gas.n_species):
    beta_z_fuel += (z_i[iSp] - z_c)*Y_fuel[iSp]/Le_sp[iSp]
    beta_z_oxidizer += (z_i[iSp] - z_c)*Y_oxidizer[iSp]/Le_sp[iSp]
    beta_z_stoch += (z_i[iSp] - z_c)*Y_stoch[iSp]/Le_sp[iSp]
pv_sp, pv_w = c.GetProgressVariableSpecies(), c.GetProgressVariableWeights()
pv_fuel = 0.0
pv_oxidizer = 0.0
pv_stoch = 0.0
for sp, w in zip(pv_sp, pv_w):
    beta_pv_fuel += w*Y_fuel[c.gas.species_index(sp)]/Le_sp[c.gas.species_index(sp)]
    beta_pv_oxidizer += w*Y_oxidizer[c.gas.species_index(sp)]/Le_sp[c.gas.species_index(sp)]
    beta_pv_stoch += w*Y_stoch[c.gas.species_index(sp)]/Le_sp[c.gas.species_index(sp)]
    pv_fuel+= w*Y_fuel[c.gas.species_index(sp)]
    pv_oxidizer+= w*Y_oxidizer[c.gas.species_index(sp)]
    pv_stoch+= w*Y_stoch[c.gas.species_index(sp)]

dpv_dz_unb = (pv_fuel - pv_oxidizer)
dpv_dz_b_lean = (pv_stoch - pv_oxidizer) / (z_stoch - 0.0)
dpv_dz_b_rich = (pv_fuel - pv_stoch) / (1.0 - z_stoch)

dBetapv_dz_unb = (beta_pv_fuel - beta_pv_oxidizer)
dBetapv_dz_b_lean = (beta_pv_stoch - beta_pv_oxidizer) / (z_stoch - 0.0)
dBetapv_dz_b_rich = (beta_pv_fuel - beta_pv_stoch) / (1.0 - z_stoch)

dBetaz_dz_unb = (beta_z_fuel - beta_z_oxidizer)
dBetaz_dz_b_lean = (beta_z_stoch - beta_z_oxidizer) / (z_stoch - 0.0)
dBetaz_dz_b_rich = (beta_z_fuel - beta_z_stoch) / (1.0 - z_stoch)


class ThermoChemVars(Enum):
    ProgVar=0
    Enth=auto()
    MixFrac=auto()
    Temp=auto()
    Cp=auto()
    M=auto()
    BetaPV=auto()
    BetaEnth1=auto()
    BetaEnth2=auto()
    BetaZ=auto()
    PPV=auto()
    N=auto()
    
def CalcThermoChemicalState(gas:ct.Solution, Y_gas, h):
    gas.Y = Y_gas 
    gas.HP = h, 101325

    T = gas.T
    z_i = c.GetMixtureFractionCoefficients()
    z_c = c.GetMixtureFractionCoeff_Carrier()
    Le_sp = c.GetConstSpecieLewisNumbers()
    pv_w, pv_sp = c.GetProgressVariableWeights(), c.GetProgressVariableSpecies()
    cp = gas.cp_mass 
    cp_i = gas.partial_molar_cp/gas.molecular_weights
    cp_c = cp_i[c.gas.species_index("N2")]
    h_i = gas.partial_molar_enthalpies/gas.molecular_weights
    h_c = h_i[gas.species_index("N2")]

    M = np.sum(gas.molecular_weights * gas.X)
    beta_z = 0
    beta_pv = 0
    beta_h1 = cp
    beta_h2 = 0
    Z = c.GetMixtureFractionConstant()
    for iSp in range(gas.n_species):
        beta_z += (z_i[iSp] - z_c)*Y_gas[iSp]/Le_sp[iSp]
        beta_h1 -= (cp_i[iSp] - cp_c)*Y_gas[iSp]/Le_sp[iSp]
        beta_h2 += (h_i[iSp] - h_c)*Y_gas[iSp]/Le_sp[iSp]
        Z += z_i[iSp] * Y_gas[iSp]
    ppv = 0
    pv = 0
    for sp, w in zip(pv_sp, pv_w):
        beta_pv += w*Y_gas[gas.species_index(sp)]/Le_sp[gas.species_index(sp)]
        ppv += w * gas.net_production_rates[gas.species_index(sp)]* gas.molecular_weights[gas.species_index(sp)]
        pv += w * Y_gas[gas.species_index(sp)]
    
    state = np.zeros(ThermoChemVars.N.value)
    state[ThermoChemVars.ProgVar.value] = pv 
    state[ThermoChemVars.Enth.value] = h
    state[ThermoChemVars.MixFrac.value] = Z
    state[ThermoChemVars.Temp.value] = T 
    state[ThermoChemVars.Cp.value] = cp 
    state[ThermoChemVars.M.value] = M 
    state[ThermoChemVars.BetaPV.value] = beta_pv
    state[ThermoChemVars.BetaEnth1.value] = beta_h1
    state[ThermoChemVars.BetaEnth2.value] = beta_h2
    state[ThermoChemVars.BetaZ.value] = beta_z 
    state[ThermoChemVars.PPV.value] = ppv
    
    
    return state

def ExtractVars(flamelet_data:np.ndarray[float],vars_flamelet:list[str]):
    ivars_species = []
    for ivar, v in enumerate(vars_flamelet):
        if "Y-" in v:
            ivars_species.append(ivar)
    
    Beta_pv = np.zeros(len(flamelet_data))
    Beta_h1 = np.zeros(len(flamelet_data))
    Beta_h2 = np.zeros(len(flamelet_data))
    Beta_z = np.zeros(len(flamelet_data))
    T_ = np.zeros(len(flamelet_data))
    WM_ = np.zeros(len(flamelet_data))
    PPV = c.ComputeProgressVariable_Source(vars_flamelet, flamelet_data)

    for i in range(len(flamelet_data)):
        c.gas.Y = flamelet_data[i, ivars_species]
        h = flamelet_data[i, vars_flamelet.index("EnthalpyTot")]
        c.gas.HP = h, 101325

        # Retrieve thermochemical state and calculate preferential diffusion scalars.
        Y_gas = c.gas.Y#[:,np.newaxis]
        z_i = c.GetMixtureFractionCoefficients()
        z_c = c.GetMixtureFractionConstant()
        Le_sp = c.GetConstSpecieLewisNumbers()
        pv_w, pv_sp = c.GetProgressVariableWeights(), c.GetProgressVariableSpecies()
        cp = c.gas.cp_mass 
        cp_i = c.gas.partial_molar_cp/c.gas.molecular_weights
        cp_c = cp_i[c.gas.species_index("N2")]
        h_i = c.gas.partial_molar_enthalpies/c.gas.molecular_weights
        h_c = h_i[c.gas.species_index("N2")]

        beta_z = 0
        beta_pv = 0
        beta_h1 = cp
        beta_h2 = 0
        for iSp in range(c.gas.n_species):
            beta_z += (z_i[iSp] - z_c)*Y_gas[iSp]/Le_sp[iSp]
            beta_h1 -= (cp_i[iSp] - cp_c)*Y_gas[iSp]/Le_sp[iSp]
            beta_h2 += (h_i[iSp] - h_c)*Y_gas[iSp]/Le_sp[iSp]
        for sp, w in zip(pv_sp, pv_w):
            beta_pv += w*Y_gas[c.gas.species_index(sp)]/Le_sp[c.gas.species_index(sp)]
        
        
        T = c.gas.T 
        WM = np.sum(c.gas.X*c.gas.molecular_weights)
        T_[i] = T 
        WM_[i] = WM 
        Beta_pv[i] = beta_pv
        Beta_h1[i] = beta_h1
        Beta_h2[i] = beta_h2
        Beta_z[i] = beta_z
    return T_, WM_, PPV, Beta_pv, Beta_h1, Beta_h2, Beta_z 
delta_h = 1e-4

def ComputeThermochemicalState(flamelet_data_filepath:str):
    with open(flamelet_data_filepath,'r') as fid:
        vars_flamelet = fid.readline().strip().split(',')
    F = np.loadtxt(flamelet_data_filepath,delimiter=',',skiprows=1)
    T_b, WM_b, ppv_b, beta_pv_b, beta_h1_b, beta_h2_b, beta_z_b = ExtractVars(F, vars_flamelet)

    F_p = F.copy()
    F_p[:, vars_flamelet.index("EnthalpyTot")] *= (1 + delta_h)
    h_p = F_p[:, vars_flamelet.index("EnthalpyTot")]
    T_p, WM_p, ppv_p, beta_pv_p, beta_h1_p, beta_h2_p, beta_z_p = ExtractVars(F_p, vars_flamelet)
    F_m = F.copy()
    F_m[:, vars_flamelet.index("EnthalpyTot")] *= (1 - delta_h)
    h_m = F_m[:, vars_flamelet.index("EnthalpyTot")]
    T_m, WM_m, ppv_m, beta_pv_m, beta_h1_m, beta_h2_m, beta_z_m = ExtractVars(F_m, vars_flamelet)

    dTdh_FD = (T_p - T_m)/((h_p - h_m))
    dTdh_ref = np.power(F[:, vars_flamelet.index("Cp")], -1)

    dWMdh_FD = (WM_p - WM_m)/((h_p - h_m))
    dWMdh_ref = np.zeros(len(F))

    dppvdh_FD = (ppv_p - ppv_m)/(2*(h_p - h_m))
    dppvdh_ref = np.zeros(len(F))

    dbetapvdh_FD = (beta_pv_p - beta_pv_m)/((h_p - h_m))
    dbetapvdh_ref = np.zeros(len(F))

    dbetah1dh_FD = (beta_h1_p - beta_h1_m)/((h_p - h_m))

    dbetah2dh_FD = (beta_h2_p - beta_h2_m)/((h_p - h_m))
    dbetah2dh_ref = 1.0 - (beta_h1_b / F[:, vars_flamelet.index("Cp")])

    dbetazdh_FD = (beta_z_p - beta_z_m)/((h_p - h_m))
    dbetazdh_ref = np.zeros(len(F))

    return [dTdh_ref, dTdh_FD], [dWMdh_ref, dWMdh_FD], [dppvdh_ref,dppvdh_FD],[dbetapvdh_ref,dbetapvdh_FD],[dbetah2dh_ref,dbetah2dh_FD], [dbetazdh_ref,dbetazdh_FD]

def mse(jac_ref, jac_pred):
    return np.average(np.power(jac_pred - jac_ref,2))
def msre(jac_ref, jac_pred):
    return np.average(np.power((jac_pred - jac_ref)/(np.abs(jac_ref)+1e-6),2))

N_T = 50
N_Z = 25
T_range = np.linspace(300, 800, N_T)
z_range = np.linspace(0.0, 1.0, N_Z)

TT = np.zeros([N_Z, N_T])
ZZ = np.zeros([N_Z, N_T])
state_calc_R = np.zeros([N_Z, N_T, ThermoChemVars.N.value])
state_calc_P = np.zeros([N_Z, N_T, ThermoChemVars.N.value])

for iz, z in enumerate(z_range):
    for iT, T in enumerate(T_range):
        c.gas.set_mixture_fraction(z, c.GetFuelString(), c.GetOxidizerString())
        c.gas.TP = T, 101325
        h =c.gas.enthalpy_mass
        Y_ref = c.gas.Y.copy()
        state_ref = CalcThermoChemicalState(c.gas, Y_ref, h)
        TT[iz, iT] = T 
        ZZ[iz, iT] = z 
        state_calc_R[iz, iT, :] = state_ref 

        eq_ratio = c.gas.equivalence_ratio(c.GetFuelString(), c.GetOxidizerString())
        is_lean = eq_ratio <= 1.0 
        c.gas.TP=300, 101325
        if (is_lean):
            c.gas.equilibrate("TP")
        else:
            c.gas.equilibrate("HP")
        c.gas.TP = T,101325
        h =c.gas.enthalpy_mass
        Y_ref = c.gas.Y.copy()
        state_ref = CalcThermoChemicalState(c.gas, Y_ref, h)
        state_calc_P[iz, iT, :] = state_ref

vals_Z_R = state_calc_R[:,:, ThermoChemVars.MixFrac.value].flatten()
vals_Z_P = state_calc_P[:,:, ThermoChemVars.MixFrac.value].flatten()
is_lean = vals_Z_P <= z_stoch 

Beta_pv_pred_R = beta_pv_oxidizer + dBetapv_dz_unb*vals_Z_R
Beta_pv_pred_P = beta_pv_stoch + dBetapv_dz_b_rich*(vals_Z_P - z_stoch)
Beta_pv_pred_P[is_lean] = beta_pv_oxidizer + dBetapv_dz_b_lean*(vals_Z_P[is_lean])
Beta_pv_ref_R = state_calc_R[:,:,ThermoChemVars.BetaPV.value].flatten()
Beta_pv_ref_P = state_calc_P[:,:,ThermoChemVars.BetaPV.value].flatten()
Beta_pv_pred = np.hstack((Beta_pv_pred_R, Beta_pv_pred_P))
Beta_pv_ref = np.hstack((Beta_pv_ref_R, Beta_pv_ref_P))

Beta_z_pred_R = beta_z_oxidizer + dBetaz_dz_unb*vals_Z_R
Beta_z_pred_P = beta_z_stoch + dBetaz_dz_b_rich*(vals_Z_P - z_stoch)
Beta_z_pred_P[is_lean] = beta_z_oxidizer + dBetaz_dz_b_lean*(vals_Z_P[is_lean])
Beta_z_ref_R = state_calc_R[:,:,ThermoChemVars.BetaZ.value].flatten()
Beta_z_ref_P = state_calc_P[:,:,ThermoChemVars.BetaZ.value].flatten()
Beta_z_pred = np.hstack((Beta_z_pred_R, Beta_z_pred_P))
Beta_z_ref = np.hstack((Beta_z_ref_R, Beta_z_ref_P))

dTdh_ref_P = np.gradient(state_calc_P[:,:, ThermoChemVars.Temp.value])[1]/np.gradient(state_calc_P[:,:, ThermoChemVars.Enth.value])[1]
dTdh_pred_P = np.power(state_calc_P[:,:,ThermoChemVars.Cp.value],-1.0)
dTdh_ref_R = np.gradient(state_calc_R[:,:, ThermoChemVars.Temp.value])[1]/np.gradient(state_calc_R[:,:, ThermoChemVars.Enth.value])[1]
dTdh_pred_R = np.power(state_calc_R[:,:,ThermoChemVars.Cp.value],-1.0)
dTdh_ref = np.hstack((dTdh_ref_R, dTdh_ref_P))
dTdh_pred = np.hstack((dTdh_pred_R, dTdh_pred_P))

dBetah2dh_ref_P = np.gradient(state_calc_P[:,:, ThermoChemVars.BetaEnth2.value])[1]/np.gradient(state_calc_P[:,:, ThermoChemVars.Enth.value])[1]
dBetah2dh_pred_P = 1.0 - state_calc_P[:,:,ThermoChemVars.BetaEnth1.value]/state_calc_P[:,:,ThermoChemVars.Cp.value]
dBetah2dh_ref_R = np.gradient(state_calc_R[:,:, ThermoChemVars.BetaEnth2.value])[1]/np.gradient(state_calc_R[:,:, ThermoChemVars.Enth.value])[1]
dBetah2dh_pred_R = 1.0 - state_calc_R[:,:,ThermoChemVars.BetaEnth1.value]/state_calc_R[:,:,ThermoChemVars.Cp.value]
dBetah2dh_ref = np.hstack((dBetah2dh_ref_P, dBetah2dh_ref_R))
dBetah2dh_pred = np.hstack((dBetah2dh_pred_P, dBetah2dh_pred_R))

fsize=20
fig, axs = plt.subplots(ncols=2,nrows=2, figsize=[10,10])

ax = axs[0,0]
pred_data = Beta_pv_pred
ref_data = Beta_pv_ref
rmse = np.sqrt(np.average(np.power(pred_data - ref_data,2)))
ax.plot(ref_data, pred_data,'.',color=color_PI,markersize=12)
ax.plot([np.min(ref_data),np.max(ref_data)],[np.min(ref_data),np.max(ref_data)],'k--')
ax.set_aspect('equal')
ax.grid(which='both')
ax.set_xlabel("Betapv ref",fontsize=fsize)
ax.set_ylabel("Betapv pred",fontsize=fsize)
ax.tick_params(which='both',labelsize=fsize)
ax.set_title("RMSE: %.3e" % rmse, fontsize=fsize)


ax = axs[0,1]
pred_data = Beta_z_pred
ref_data = Beta_z_ref
rmse = np.sqrt(np.average(np.power(pred_data - ref_data,2)))
ax.plot(ref_data, pred_data,'.',color=color_PI,markersize=12)
ax.plot([np.min(ref_data),np.max(ref_data)],[np.min(ref_data),np.max(ref_data)],'k--')
ax.set_aspect('equal')
ax.grid(which='both')
ax.set_xlabel("Betaz ref",fontsize=fsize)
ax.set_ylabel("Betaz pred",fontsize=fsize)
ax.tick_params(which='both',labelsize=fsize)
ax.set_title("RMSE: %.3e" % rmse, fontsize=fsize)

ax = axs[1,0]
pred_data = dTdh_pred
ref_data = dTdh_ref
rmse = np.sqrt(np.average(np.power(pred_data - ref_data,2)))
ax.plot(ref_data, pred_data,'.',color=color_PI,markersize=12)
ax.plot([np.min(ref_data),np.max(ref_data)],[np.min(ref_data),np.max(ref_data)],'k--')
ax.set_aspect('equal')
ax.grid(which='both')
ax.set_xlabel("dTdh ref",fontsize=fsize)
ax.set_ylabel("dTdh pred",fontsize=fsize)
ax.tick_params(which='both',labelsize=fsize)
ax.set_title("RMSE: %.3e" % rmse, fontsize=fsize)

ax = axs[1,1]
pred_data = dBetah2dh_pred
ref_data = dBetah2dh_ref
rmse = np.sqrt(np.average(np.power(pred_data - ref_data,2)))
ax.plot(ref_data, pred_data,'.',color=color_PI,markersize=12)
ax.plot([np.min(ref_data),np.max(ref_data)],[np.min(ref_data),np.max(ref_data)],'k--')
ax.set_aspect('equal')
ax.grid(which='both')
ax.set_xlabel("dBh2dh ref",fontsize=fsize)
ax.set_ylabel("dBh2dh pred",fontsize=fsize)
ax.tick_params(which='both',labelsize=fsize)
ax.set_title("RMSE: %.3e" % rmse, fontsize=fsize)

fig.tight_layout()

fig.savefig("../Images/Jacobians_verification.eps",format='eps',bbox_inches='tight')
plt.show()


# fig, axs = plt.subplots(ncols=2,nrows=1,figsize=[10,10])
# N_flames = 0
# MSE_T = 0.0
# MSE_WM = 0.0
# MSE_ppv = 0.0
# MSE_betapv = 0.0
# MSE_betaz = 0.0
# MSE_betah2=0.0

# freeflame_dir = c.GetOutputDir()+"/freeflame_data/"
# for iphi in tqdm(range(len(os.listdir(freeflame_dir)))):
#     phi = os.listdir(freeflame_dir)[iphi]

#     thingy = freeflame_dir + "/" + phi + "/"
#     for f in os.listdir(thingy):
#         dTdh, dWMdh, dppvdh, dbetapvdh, dbetah2dh, dbetazdh = ComputeThermochemicalState(thingy + "/" + f)
#         axs[0].plot(dTdh[0], dTdh[1],'k.')
#         axs[1].plot(dbetah2dh[0], dbetah2dh[1],'k.')
#         MSE_T += msre(dTdh[0], dTdh[1])

#         MSE_WM += mse(dWMdh[0], dWMdh[1])
#         MSE_betapv += mse(dbetapvdh[0], dbetapvdh[1])
#         MSE_betah2 += msre(dbetah2dh[0], dbetah2dh[1])
#         MSE_betaz += mse(dbetazdh[0], dbetazdh[1])
#         N_flames += 1
# freeflame_dir = c.GetOutputDir()+"/burnerflame_data/"
# for iphi in tqdm(range(len(os.listdir(freeflame_dir)))):
#     phi = os.listdir(freeflame_dir)[iphi]

#     thingy = freeflame_dir + "/" + phi + "/"
#     for f in os.listdir(thingy):
#         dTdh, dWMdh, dppvdh, dbetapvdh, dbetah2dh, dbetazdh = ComputeThermochemicalState(thingy + "/" + f)
#         axs[0].plot(dTdh[0], dTdh[1],'k.')
#         axs[1].plot(dbetah2dh[0], dbetah2dh[1],'k.')
#         MSE_T += msre(dTdh[0], dTdh[1])
#         MSE_WM += mse(dWMdh[0], dWMdh[1])
#         MSE_betapv += mse(dbetapvdh[0], dbetapvdh[1])
#         MSE_betah2 += msre(dbetah2dh[0], dbetah2dh[1])
#         MSE_betaz += mse(dbetazdh[0], dbetazdh[1])
#         N_flames += 1
# MSE_T /= N_flames
# MSE_WM /= N_flames
# MSE_ppv /= N_flames 
# MSE_betapv /= N_flames
# MSE_betaz /= N_flames
# MSE_betah2 /= N_flames
# print("MSE Temperature Jacobian: %.4e" % MSE_T)
# print("MSE WM Jacobian: %.4e" % MSE_WM)
# print("MSE beta pv Jacobian: %.4e" % MSE_betapv)
# print("MSE beta h2 Jacobian: %.4e" % MSE_betah2)
# print("MSE beta z Jacobian: %.4e" % MSE_betaz)



# plt.show()