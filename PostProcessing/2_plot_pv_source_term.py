import numpy as np 
import cantera as ct
import matplotlib.pyplot as plt
from su2dataminer.config import Config_FGM 
from su2dataminer.manifold import Train_FGM_PINN


config_PINN = Config_FGM("../su2dm_config_PIML.cfg")
config_DF = Config_FGM("../su2dm_config_DF.cfg")


def PredictThermoChemicalVars(CV_in, iGroup, offset_DF=0,offset_PINN=0):
    pred_PIML = np.zeros(len(CV_in))
    pred_DF = np.zeros(len(CV_in))
    
    MLP_PINN = Train_FGM_PINN(config_PINN, iGroup)
    w, b = config_PINN.GetWeightsBiases(iGroup)
    #b[-1] += offset_PINN/config_PINN._scaler_function_vals_out[iGroup][0][1]
    MLP_PINN.SetWeightsBiases(w, b)
    MLP_PINN.SetActivationFunction("swish")
    MLP_PINN.InitializeWeights_and_Biases()
    MLP_PINN.Preprocessing()


    MLP_DF = Train_FGM_PINN(config_DF, iGroup)
    
    w, b = config_DF.GetWeightsBiases(iGroup)
    
    #b[-1] += offset_DF/config_DF._scaler_function_vals_out[iGroup][0][1]
    MLP_DF.SetWeightsBiases(w, b)
    MLP_DF.SetActivationFunction("swish")
    MLP_DF.InitializeWeights_and_Biases()
    MLP_DF.Preprocessing()

    pred_PIML = MLP_PINN.EvaluateMLP(CV_in)[:,0]
    pred_DF = MLP_DF.EvaluateMLP(CV_in)[:, 0]
    return pred_PIML, pred_DF 


phi_range = np.linspace(0.2, 6.0, 200)
Tu_range = np.linspace(300, 800, 200)

xx = np.zeros([len(phi_range), len(Tu_range)])
yy = np.zeros([len(phi_range), len(Tu_range)])
vals_pv = np.zeros([len(phi_range), len(Tu_range)])
vals_enth =np.zeros([len(phi_range), len(Tu_range)])
vals_Z = np.zeros([len(phi_range), len(Tu_range)])
for iphi, p in enumerate(phi_range):
    for iT, T in enumerate(Tu_range):
        pv, h, z = config_PINN.GetUnburntScalars(p, T)
        xx[iphi, iT] = p 
        yy[iphi, iT] = T 
        vals_pv[iphi, iT] = pv 
        vals_enth[iphi, iT] = h 
        vals_Z[iphi, iT] = z 

CV_vals_unb = np.vstack((vals_pv.flatten(), vals_enth.flatten(), vals_Z.flatten())).T 
ppv_PIML, ppv_DF = PredictThermoChemicalVars(CV_vals_unb, 9)
offset_PIML = -np.average(ppv_PIML)
offset_DF = -np.average(ppv_DF)
ppv_PIML, ppv_DF = PredictThermoChemicalVars(CV_vals_unb, 9, offset_DF, offset_PIML)
ppv_PIML = np.reshape(ppv_PIML, xx.shape)
ppv_DF = np.reshape(ppv_DF, xx.shape)

N=4
plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.cubehelix(np.linspace(0,1,N)))
colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
color_ref = colors[0]
color_DF = colors[1]
color_PI = colors[2]

fsize=20

fig = plt.figure(figsize=[10,10])
ax = plt.axes(projection='3d')
handle_DNN=ax.plot_surface(xx, yy, ppv_DF,alpha=0.5,color=color_DF,label="DF")
handle_PINN=ax.plot_surface(xx, yy, ppv_PIML,alpha=0.5,color=color_PI,label="PIML")
ax.set_xlabel("Temperature",fontsize=fsize)
ax.set_ylabel("phi",fontsize=fsize)
ax.set_zlabel("ppv",fontsize=fsize)
ax.tick_params(which='both',labelsize=fsize)
lgd = ax.legend(handles=[handle_DNN,handle_PINN],fontsize=fsize,ncols=3,loc='upper center',bbox_to_anchor=(0.5, -0.07))
lgd.legend_handles[0].set_facecolor(color_DF)
lgd.legend_handles[0].set_edgecolor(color_DF)
lgd.legend_handles[1].set_facecolor(color_PI)
lgd.legend_handles[1].set_edgecolor(color_PI)
lgd.legend_handles[0].set_alpha(1.0)
lgd.legend_handles[1].set_alpha(1.0)

# fig = plt.figure()
# ax = plt.axes(projection='3d')
# ax.plot_surface(xx, yy, ppv_PIML,color=color_PI, alpha=0.7)
# ax.plot_surface(xx, yy, ppv_DF,color=color_DF, alpha=0.7)
# ax.set_xlabel("Equivalence ratio p [-]",fontsize=fsize)
# ax.set_ylabel("Temperature [K]",fontsize=fsize)
# ax.set_zlabel("Progress variable source term",fontsize=fsize)
fig.tight_layout()
fig.savefig("../Images/PPV_3D_plane.pdf",format='pdf',bbox_inches='tight')
plt.show()