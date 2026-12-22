import numpy as np 
import matplotlib.pyplot as plt 

e_PIML_file = "../SU2_Simulations/FlatPlate/ConsistencyErrors_PIML.csv" 
e_DF_file = "../SU2_Simulations/FlatPlate/ConsistencyErrors_DF.csv" 
with open(e_DF_file,'r') as fid:
    vars = fid.readline().strip().split(',')

e_PIML = np.loadtxt(e_PIML_file,delimiter=',',skiprows=1)
e_DF = np.loadtxt(e_DF_file,delimiter=',',skiprows=1)

vals_phi = e_PIML[:,0]
N=4
plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.cubehelix(np.linspace(0,1,N)))
colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
color_ref = colors[0]
color_DF = colors[1]
color_PI = colors[2]

x_range = np.array([s for s in range(np.shape(e_PIML)[1]-1)])

w = 0.7
w_bar = w / (2)
y_min=1e6
y_max=0 

fig, axs = plt.subplots(ncols=1,nrows=3,figsize=[10,12])
axs[0].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=e_DF[0, 1:],width=w_bar,color=color_DF,zorder=3)
axs[0].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=e_PIML[0, 1:],width=w_bar,color=color_PI,zorder=3)
axs[0].set_yscale('log')
axs[0].grid(which='both')
axs[0].set_xticks(x_range)
axs[0].set_xticklabels(vars[1:])
axs[0].set_ylabel("eQ",fontsize=20)
axs[0].tick_params(which='both',labelsize=20)
axs[0].set_title("phi=%.2f" % vals_phi[0],fontsize=20)
y_min = min(y_min, axs[0].get_ylim()[0])
y_max = max(y_max, axs[0].get_ylim()[1])

axs[1].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=e_DF[1, 1:],width=w_bar,color=color_DF,zorder=3)
axs[1].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=e_PIML[1, 1:],width=w_bar,color=color_PI,zorder=3)
axs[1].set_yscale('log')
axs[1].grid(which='both')
axs[1].set_xticks(x_range)
axs[1].set_xticklabels(vars[1:])
axs[1].set_ylabel("eQ",fontsize=20)
axs[1].tick_params(which='both',labelsize=20)
axs[1].set_title("phi=%.2f" % vals_phi[1],fontsize=20)
y_min = min(y_min, axs[1].get_ylim()[0])
y_max = max(y_max, axs[1].get_ylim()[1])

axs[2].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=e_DF[2, 1:],width=w_bar,color=color_DF,zorder=3,label="DF")
axs[2].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=e_PIML[2, 1:],width=w_bar,color=color_PI,zorder=3,label="PIML")
axs[2].set_yscale('log')
axs[2].grid(which='both')
axs[2].set_xticks(x_range)
axs[2].set_xticklabels(vars[1:])
axs[2].set_ylabel("eQ",fontsize=20)
axs[2].tick_params(which='both',labelsize=20)
axs[2].set_title("phi=%.2f" % vals_phi[2],fontsize=20)
y_min = min(y_min, axs[2].get_ylim()[0])
y_max = max(y_max, axs[2].get_ylim()[1])

axs[0].set_ylim(y_min, y_max)
axs[1].set_ylim(y_min, y_max)
axs[2].set_ylim(y_min, y_max)

axs[2].legend(fontsize=20,ncols=N,loc="upper center",bbox_to_anchor=[0.5, -0.17],fancybox=True,shadow=True)
fig.tight_layout()
fig.savefig("../Images/FlatPlate_consistency_errors.eps",format='eps',bbox_inches='tight')
plt.show()