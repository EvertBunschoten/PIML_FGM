from su2dataminer.config import Config_FGM
from su2dataminer.manifold import Train_FGM_PINN
import numpy as np
import cantera as ct 
import os
SU2_config_options = """

VOLUME_FILENAME = flow_burner___EXTENSION__
RESTART_FILENAME= restart_burner___EXTENSION__
RESTART_SOL=__RESTART__
SOLUTION_FILENAME=restart_burner___RESTART_EXTENSION__.dat
CONV_FILENAME=history_burner___EXTENSION__
FILENAMES_INTERPOLATOR= (__MLP_FILENAMES__)


INC_VELOCITY_INIT= (__U_INIT__, 0.0, 0.0)
MARKER_INLET=(inlet, 300,  __U_INLET__,1,0,0)
MARKER_ISOTHERMAL=(wall,300)
MARKER_SPECIES_STRONG_BC=(wall)
%
% ---------------- INCOMPRESSIBLE FLOW CONDITION DEFINITION -------------------%
%
SOLVER = INC_NAVIER_STOKES
INC_DENSITY_MODEL= VARIABLE
INC_ENERGY_EQUATION = YES
INC_DENSITY_INIT= 1.00
INC_TEMPERATURE_INIT= 300
INC_NONDIM= DIMENSIONAL

% -------------------- FLUID MODEL --------------------------------------- %
%
FLUID_MODEL= FLUID_FLAMELET
INTERPOLATION_METHOD= MLP

% FGM controlling variable names (must include mixture fraction for partial 
% premixed cases)
CONTROLLING_VARIABLE_NAMES=(ProgressVariable,EnthalpyTot,MixtureFraction)
LOOKUP_NAMES=(ProdRateTot_PV)
CONTROLLING_VARIABLE_SOURCE_NAMES=(ProdRateTot_PV,NULL,NULL)
% -------------------- SCALAR TRANSPORT ---------------------------------------%
%
KIND_SCALAR_MODEL= FLAMELET      
DIFFUSIVITY_MODEL= FLAMELET
VISCOSITY_MODEL= FLAMELET
CONDUCTIVITY_MODEL= FLAMELET

PREFERENTIAL_DIFFUSION=YES
FLAME_INIT_METHOD= __INIT_OPTION__
SPARK_INIT=(1e-3, 0.0, 0.0, 1e-4, 200, 20)
SPARK_REACTION_RATES=(2000, 0,0)

CONV_NUM_METHOD_SPECIES= BOUNDED_SCALAR

MUSCL_SPECIES= YES
TIME_DISCRE_SPECIES= EULER_IMPLICIT
SPECIES_CLIPPING= NO
SPECIES_INIT=(__SCALAR_INIT__)
MARKER_INLET_SPECIES = (inlet, __SCALAR_INIT__)


INC_INLET_TYPE= VELOCITY_INLET
CFL_REDUCTION_SPECIES= 1.0
% 
% ---------------------- REFERENCE VALUE DEFINITION ---------------------------%
%
REF_ORIGIN_MOMENT_X = 0.25
REF_ORIGIN_MOMENT_Y = 0.00
REF_ORIGIN_MOMENT_Z = 0.00
REF_LENGTH= 1.0
REF_AREA= 1.0
%
% -------------------- BOUNDARY CONDITION DEFINITION --------------------------%
%

MARKER_EULER=(sides)

INC_OUTLET_TYPE= PRESSURE_OUTLET
INC_INLET_DAMPING = 0.05
INC_OUTLET_DAMPING = 0.05
MARKER_OUTLET= (outlet, 0.0)
%
% ------------- COMMON PARAMETERS DEFINING THE NUMERICAL METHOD ---------------%
%
NUM_METHOD_GRAD= GREEN_GAUSS
CFL_NUMBER= 10
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.99, 1.01, 10.0, 200, 1e-4, 100)
INNER_ITER= 10000
%
% ------------------------ LINEAR SOLVER DEFINITION ---------------------------%
%
LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= LU_SGS
LINEAR_SOLVER_ERROR= 1E-04
LINEAR_SOLVER_ITER= 15
%
% -------------------------- MULTIGRID PARAMETERS -----------------------------%
%
MGLEVEL= 0
%
% -------------------- FLOW NUMERICAL METHOD DEFINITION -----------------------%
%
CONV_NUM_METHOD_FLOW= FDS
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW = NONE
TIME_DISCRE_FLOW= EULER_IMPLICIT
%
% --------------------------- CONVERGENCE PARAMETERS --------------------------%
%
CONV_RESIDUAL_MINVAL= -15
CONV_STARTITER= 10
CONV_CAUCHY_ELEMS= 100
CONV_CAUCHY_EPS= 1E-6
OUTPUT_WRT_FREQ= 20
SCREEN_OUTPUT = INNER_ITER RMS_RES CUSTOM LINSOL
HISTORY_OUTPUT = RMS_RES CUSTOM CFL_NUMBER
VOLUME_OUTPUT = SOLUTION RESIDUAL SENSITIVITY PRIMITIVE SOURCE MESH_QUALITY LOOKUP
CONV_FIELD = RMS_ProgressVariable RMS_EnthalpyTot RMS_MixtureFraction
WRT_ZONE_HIST= YES
%
% ------------------------- INPUT/OUTPUT INFORMATION --------------------------%
%
OUTPUT_PRECISION= 16
TABULAR_FORMAT = CSV
MESH_FORMAT=SU2
MESH_FILENAME= ../premixed_flame_mesh.su2


WRT_PERFORMANCE = NO 
SCREEN_WRT_FREQ_INNER = 1
SCREEN_WRT_FREQ_OUTER = 1


SLOPE_LIMITER_SPECIES = VENKATAKRISHNAN
VENKAT_LIMITER_COEFF= 0.02
OUTPUT_FILES=(RESTART, PARAVIEW_MULTIBLOCK)

"""
c_PIML = Config_FGM("../../su2dm_config_PIML.cfg")

delta_ppv_PIML = 0
str_PIML=[]
for iGroup in range(c_PIML.GetNMLPOutputGroups()):
    if iGroup==9:
        _, b = c_PIML.GetWeightsBiases(iGroup)
        scale_ppv = c_PIML._scaler_function_vals_out[iGroup][0][1]
        b[-1] += delta_ppv_PIML / scale_ppv
        c_PIML.SetBiases(b, iGroup)
    c_PIML.WriteSU2MLP("MLP_PIML", iGroup)
    str_PIML.append("MLP_PIML_%i.mlp" % (iGroup+1))

c_DF = Config_FGM("../../su2dm_config_DF.cfg")
str_DF = []
delta_ppv_DF = 0.0
for iGroup in range(c_DF.GetNMLPOutputGroups()):
    if iGroup==9:
        _, b = c_DF.GetWeightsBiases(iGroup)
        scale_ppv = c_DF._scaler_function_vals_out[iGroup][0][1]
        b[-1] += delta_ppv_DF / scale_ppv
        c_DF.SetBiases(b, iGroup)
    c_DF.WriteSU2MLP("MLP_DF", iGroup)
    str_DF.append("MLP_DF_%i.mlp" % (iGroup+1))

str_PIML = ",".join(s for s in str_PIML)
str_DF = ",".join(s for s in str_DF)

main_dir = os.getcwd()

MLP_PINN = Train_FGM_PINN(c_PIML, 9)
w_PI, b_PI = c_PIML.GetWeightsBiases(9)
MLP_PINN.SetWeightsBiases(w_PI, b_PI)
MLP_PINN.SetActivationFunction("swish")
MLP_PINN.InitializeWeights_and_Biases()
MLP_PINN.Preprocessing()

MLP_DF = Train_FGM_PINN(c_DF, 9)
w_DF, b_DF = c_DF.GetWeightsBiases(9)
MLP_DF.SetWeightsBiases(w_DF, b_DF)
MLP_DF.SetActivationFunction("swish")
MLP_DF.InitializeWeights_and_Biases()
MLP_DF.Preprocessing()

for val_phi in [0.5, 0.75, 1.0]:

    pv_unb, h_unb, Z_unb = c_PIML.GetUnburntScalars(val_phi, 300)
    CV_unb = np.array([[pv_unb, h_unb, Z_unb]])
    ppv_unb_PI = MLP_PINN.EvaluateMLP(CV_unb)[0,0]
    delta_ppv_PIML = -ppv_unb_PI
    ppv_unb_DF = MLP_DF.EvaluateMLP(CV_unb)[0,0]
    delta_ppv_DF = -ppv_unb_DF
    # os.chdir(main_dir + ("/Phi%03d/" % (100*val_phi)))
    # str_PIML=[]
    # for iGroup in range(c_PIML.GetNMLPOutputGroups()):
    #     if iGroup==9:
    #         _, b = c_PIML.GetWeightsBiases(iGroup)
    #         scale_ppv = c_PIML._scaler_function_vals_out[iGroup][0][1]
    #         b[-1] += delta_ppv_PIML / scale_ppv
    #         c_PIML.SetBiases(b, iGroup)
    #     c_PIML.WriteSU2MLP("MLP_PIML", iGroup)
    #     str_PIML.append("MLP_PIML_%i.mlp" % (iGroup+1))
    # c_PIML.SetBiases(b_PI, 9)

    # str_DF = []
    # for iGroup in range(c_DF.GetNMLPOutputGroups()):
    #     if iGroup==9:
    #         _, b = c_DF.GetWeightsBiases(iGroup)
    #         scale_ppv = c_DF._scaler_function_vals_out[iGroup][0][1]
    #         b[-1] += delta_ppv_DF / scale_ppv
    #         c_DF.SetBiases(b, iGroup)
    #     c_DF.WriteSU2MLP("MLP_DF", iGroup)
    #     str_DF.append("MLP_DF_%i.mlp" % (iGroup+1))
    # c_DF.SetBiases(b_DF, 9)


    Tu = 300
    __initial_grid_length:float = 1e-2  # Flamelet grid width
    __initial_grid_Np:int = 30          # Number of initial grid nodes.
    initialgrid = np.linspace(0, __initial_grid_length, __initial_grid_Np)


    c_PIML.gas.set_equivalence_ratio(val_phi, c_PIML.GetFuelString(), c_PIML.GetOxidizerString())
    c_PIML.gas.TP=Tu,101325
    flame:ct.FreeFlame = ct.FreeFlame(c_PIML.gas, grid=initialgrid)
    flame.set_refine_criteria(ratio=2, slope=0.025, curve=0.025)
    flame.transport_model = c_PIML.GetTransportModel()

    flame.solve(loglevel=0, refine_grid=True, auto=True)

    # Computing mass flow rate for later burner flame evaluation
    u_flame = flame.velocity[0]

    pv_init, h_init, z_init = c_PIML.GetUnburntScalars(val_phi, Tu)
    SU2_config_c = SU2_config_options.replace("__U_INLET__", "%.4e" % u_flame)
    SU2_config_c = SU2_config_c.replace("__U_INIT__", "%.4e" % (2*u_flame))
    scalars_init = "%+.6e,%+.6e,%+.6e" % (pv_init, h_init, z_init)
    SU2_config_c = SU2_config_c.replace("__SCALAR_INIT__", scalars_init)

    SU2_config_DF = SU2_config_c
    SU2_config_PIML = SU2_config_c 
    SU2_config_DF = SU2_config_DF.replace("__EXTENSION__", ("DF_phi%i" % (100*val_phi)))
    SU2_config_DF = SU2_config_DF.replace("__RESTART_EXTENSION__", ("PIML_phi%i" % (100*val_phi)))
    SU2_config_DF = SU2_config_DF.replace("__RESTART__", ("YES"))
    SU2_config_DF = SU2_config_DF.replace("__INIT_OPTION__", ("NONE"))
    SU2_config_DF = SU2_config_DF.replace("__MLP_FILENAMES__", str_DF)


    SU2_config_PIML = SU2_config_PIML.replace("__EXTENSION__", ("PIML_phi%i" % (100*val_phi)))
    SU2_config_PIML = SU2_config_PIML.replace("__MLP_FILENAMES__", str_PIML)
    SU2_config_PIML = SU2_config_PIML.replace("__RESTART_EXTENSION__", ("PIML_phi%i" % (100*val_phi)))
    SU2_config_PIML = SU2_config_PIML.replace("__RESTART__", ("NO"))
    SU2_config_PIML = SU2_config_PIML.replace("__INIT_OPTION__", ("SPARK"))

    with open("config_SU2_DF_phi%i.cfg" % (100*val_phi), "w+") as fid:
        fid.write(SU2_config_DF)

    with open("config_SU2_PIML_phi%i.cfg" % (100*val_phi), "w+") as fid:
        fid.write(SU2_config_PIML)

    