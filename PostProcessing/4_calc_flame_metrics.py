import matplotlib.pyplot as plt
import numpy as np 

phis = [0.5, 0.75, 1.0]
A_in = 8e-4
mdot_fluent = [0.000404155815, 0.0010730997536,0.0015026541279999999]
avg_deltap_fluent = [1.9631625,14.2158749,28.6914999]
avg_rho_in_fluent = [0.98271625,0.910764999,0.84945625]

mdot_PIML = [0.00040464127797249996,0.0010724649691875,0.0015001223286]
avg_deltap_PIML = [2.0448125,14.6151249999999,31.719749999]
avg_rho_in_PIML = [0.98261124999999,0.91048125,0.8492925]

t_flame_fluent = [3.9208e-04, 2.9154e-04, 2.7141e-04]
t_flame_FGM_DF = [3.7391e-04,2.9466e-04, np.nan]
t_flame_FGM_PIML = [3.6273e-04,  2.9299e-04, 2.7224e-04]

h_flame_fluent = [7.4000e-04, 8.1000e-04, 7.8000e-04]
h_flame_FGM_DF = [6.7613e-04,7.8464e-04, np.nan]
h_flame_FGM_PIML = [6.4274e-04, 7.6795e-04, 7.5125e-04]

CD_fluent = [2.5719e-01, 2.6360e-01, 2.6903e-01]#[float(m/(A_in*np.sqrt(2*r*dp))) for m, r, dp in zip(mdot_fluent, avg_rho_in_fluent, avg_deltap_fluent)]
CD_FGM_DF = [2.5463e-01, 2.5741e-01, np.nan]
CD_FGM_PIML = [2.5963e-01, 2.6001e-01, 2.5556e-01]#[float(m/(A_in*np.sqrt(2*r*dp))) for m, r, dp in zip(mdot_PIML, avg_rho_in_PIML, avg_deltap_PIML)]

mu_in_fluent = [1.8434875e-05, 1.8434875e-05, 1.8343375e-05]
u_in_fluent = [5.1408e-01,1.4728e+00,2.2112e+00]
Re_in_fluent = [float(r*u*A_in/mu) for r, u, mu in zip(avg_rho_in_fluent, u_in_fluent, mu_in_fluent)]



e_CD_PIML = [100*np.abs((cd_pi - cd_ref)/cd_ref) for cd_pi, cd_ref in zip(CD_FGM_PIML, CD_fluent)]
e_CD_DF = [100*np.abs((cd_pi - cd_ref)/cd_ref)for cd_pi, cd_ref in zip(CD_FGM_DF, CD_fluent)]

e_tflame_PIML = [100*np.abs((cd_pi - cd_ref)/cd_ref) for cd_pi, cd_ref in zip(t_flame_FGM_PIML, t_flame_fluent)]
e_tflame_DF = [100*np.abs((cd_pi - cd_ref)/cd_ref)for cd_pi, cd_ref in zip(t_flame_FGM_DF, t_flame_fluent)]

e_hflame_PIML = [100*np.abs((cd_pi - cd_ref)/cd_ref) for cd_pi, cd_ref in zip(h_flame_FGM_PIML, h_flame_fluent)]
e_hflame_DF = [100*np.abs((cd_pi - cd_ref)/cd_ref) for cd_pi, cd_ref in zip(h_flame_FGM_DF, h_flame_fluent)]

N=4
plt.rcParams["axes.prop_cycle"] = plt.cycler("color", plt.cm.cubehelix(np.linspace(0,1,N)))
colors = plt.rcParams['axes.prop_cycle'].by_key()['color']
color_ref = colors[0]
color_DF = colors[1]
color_PI = colors[2]

fig, axs = plt.subplots(ncols=1,nrows=3,figsize=[10,14])

x_range = np.array([s for s in range(3)])
fsize=20
w = 0.7
w_bar = w / (2)
y_min=1e6
y_max=0 

#axs[0].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=CD_fluent,width=w_bar,color=color_ref,zorder=3)
axs[0].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=e_CD_DF,width=w_bar,color=color_DF,zorder=3)
axs[0].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=e_CD_PIML,width=w_bar,color=color_PI,zorder=3)

axs[1].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=e_tflame_DF,width=w_bar,color=color_DF,zorder=3)
axs[1].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=e_tflame_PIML,width=w_bar,color=color_PI,zorder=3)
#axs[1].bar(x=x_range+ (0.5 + 2)*w_bar - 0.5*w,height=[1000*t for t in t_flame_FGM_PIML],width=w_bar,color=color_PI,zorder=3)

axs[2].bar(x=x_range+ (0.5 + 0)*w_bar - 0.5*w,height=e_hflame_DF,width=w_bar,color=color_DF,zorder=3,label='DF')
axs[2].bar(x=x_range+ (0.5 + 1)*w_bar - 0.5*w,height=e_hflame_PIML,width=w_bar,color=color_PI,zorder=3,label='PIML')

axs[2].legend(fontsize=20,ncols=2,loc="upper center",bbox_to_anchor=[0.5, -0.24],fancybox=True,shadow=True)

axs[0].set_xticks([0, 1, 2])
axs[0].set_xticklabels(["0.50", "0.75", "1.00"])

axs[0].tick_params(which='both',labelsize=fsize)
axs[0].set_ylabel("eCD",fontsize=fsize)
axs[0].set_xlabel("phi",fontsize=fsize)
axs[0].grid()
axs[0].set_title("Discharge coefficient",fontsize=fsize)

axs[1].set_xticks([0, 1, 2])
axs[1].set_xticklabels(["0.50", "0.75", "1.00"])
axs[1].tick_params(which='both',labelsize=fsize)
axs[1].set_ylabel("etflame",fontsize=fsize)
axs[1].set_xlabel("phi",fontsize=fsize)
axs[1].grid()
axs[1].set_title("Flame thickness",fontsize=fsize)


axs[2].set_xticks([0, 1, 2])
axs[2].set_xticklabels(["0.50", "0.75", "1.00"])
axs[2].tick_params(which='both',labelsize=fsize)
axs[2].set_ylabel("ehflame",fontsize=fsize)
axs[2].set_xlabel("phi",fontsize=fsize)
axs[2].grid()
axs[2].set_title("Flame height",fontsize=fsize)

fig.tight_layout()

fig.savefig("../Images/flame_solution_metrics.eps", format='eps',bbox_inches='tight')

print("Equivalence ratio & 0.50 & 0.75 & 1.00\\")
print("Discharge coefficient & %.2f & %.2f & %.2f\\" % (e_CD_PIML[0], e_CD_PIML[1], e_CD_PIML[2]))
print("Flame thickness & %.2f & %.2f & %.2f\\" % ( e_tflame_PIML[0], e_tflame_PIML[1], e_tflame_PIML[2]))
print("Flame height & %.2f & %.2f & %.2f\\" % ( e_hflame_PIML[0],  e_hflame_PIML[1], e_hflame_PIML[2]))

print("CD Fluent:")
print(",".join("%.4e" % p for p in CD_fluent))
print("CD FGM PIML:")
print(",".join("%.4e" % p for p in CD_FGM_PIML))