from su2dataminer.config import Config_FGM
SU2_config_string = """

VOLUME_FILENAME = flow_flatplate___EXTENSION__
RESTART_FILENAME= restart_flatplate___EXTENSION__
CONV_FILENAME=history_flatplate___EXTENSION__
FILENAMES_INTERPOLATOR= (__MLP_FILENAMES__)


INC_VELOCITY_INIT= (0.565, 0.0, 0.0)
MARKER_INLET=(inlet, 300, 0.565 ,1,0,0)
MARKER_ISOTHERMAL=(wall,600)

SOLVER = INC_NAVIER_STOKES
INC_DENSITY_MODEL= VARIABLE
INC_ENERGY_EQUATION = YES
INC_DENSITY_INIT= 1.00
INC_TEMPERATURE_INIT= 300
INC_NONDIM= DIMENSIONAL


FLUID_MODEL= FLUID_FLAMELET
INTERPOLATION_METHOD= MLP

CONTROLLING_VARIABLE_NAMES=(ProgressVariable,EnthalpyTot,MixtureFraction)
LOOKUP_NAMES=(ProdRateTot_PV, Beta_Enth_Thermal, Beta_Enth,MolarWeightMix,Beta_ProgVar,Beta_MixFrac)
CONTROLLING_VARIABLE_SOURCE_NAMES=(NULL,NULL,NULL)

KIND_SCALAR_MODEL= FLAMELET      
DIFFUSIVITY_MODEL= FLAMELET
VISCOSITY_MODEL= FLAMELET
CONDUCTIVITY_MODEL= FLAMELET

PREFERENTIAL_DIFFUSION=YES
FLAME_INIT_METHOD= NONE

CONV_NUM_METHOD_SPECIES= BOUNDED_SCALAR

MUSCL_SPECIES= YES
TIME_DISCRE_SPECIES= EULER_IMPLICIT
SPECIES_CLIPPING= NO
SPECIES_INIT=(__INIT_FGMVARS__)
MARKER_INLET_SPECIES = (inlet, __INIT_FGMVARS__)


INC_INLET_TYPE= VELOCITY_INLET
CFL_REDUCTION_SPECIES= 1.0

REF_ORIGIN_MOMENT_X = 0.25
REF_ORIGIN_MOMENT_Y = 0.00
REF_ORIGIN_MOMENT_Z = 0.00
REF_LENGTH= 1.0
REF_AREA= 1.0

MARKER_EULER=(sym_plane)

INC_OUTLET_TYPE= PRESSURE_OUTLET
INC_INLET_DAMPING = 0.05
INC_OUTLET_DAMPING = 0.05
MARKER_OUTLET= (outlet, 0.0)

NUM_METHOD_GRAD= GREEN_GAUSS
CFL_NUMBER= 10
CFL_ADAPT= YES
CFL_ADAPT_PARAM= ( 0.99, 1.01, 10.0, 200, 1e-4, 100)
INNER_ITER= 1000

LINEAR_SOLVER= FGMRES
LINEAR_SOLVER_PREC= LU_SGS
LINEAR_SOLVER_ERROR= 1E-04
LINEAR_SOLVER_ITER= 15

MGLEVEL= 0

CONV_NUM_METHOD_FLOW= FDS
MUSCL_FLOW= YES
SLOPE_LIMITER_FLOW = NONE
TIME_DISCRE_FLOW= EULER_IMPLICIT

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

OUTPUT_PRECISION= 16
TABULAR_FORMAT = CSV
RESTART_SOL=NO
MESH_FORMAT=SU2
MESH_FILENAME= flatplate.su2


WRT_PERFORMANCE = NO 
SCREEN_WRT_FREQ_INNER = 1
SCREEN_WRT_FREQ_OUTER = 1


SLOPE_LIMITER_SPECIES = VENKATAKRISHNAN
VENKAT_LIMITER_COEFF= 0.02
OUTPUT_FILES=(RESTART, PARAVIEW_MULTIBLOCK)
"""

c_PIML = Config_FGM("../../su2dm_config_PIML.cfg")
str_PIML = []
for iGroup in range(c_PIML.GetNMLPOutputGroups()):
    c_PIML.WriteSU2MLP("MLP_PIML", iGroup)
    str_PIML.append("MLP_PIML_%i.mlp" % (iGroup+1))
str_PIML = ",".join(s for s in str_PIML)

c_DF = Config_FGM("../../su2dm_config_DF.cfg")
str_DF = []
for iGroup in range(c_DF.GetNMLPOutputGroups()):
    c_DF.WriteSU2MLP("MLP_DF", iGroup)
    str_DF.append("MLP_DF_%i.mlp" % (iGroup+1))
str_DF = ",".join(s for s in str_DF)


for val_phi in [0.5, 0.75, 1.0]:
    Tu = 300
    pv_init, enth_init, z_init = c_PIML.GetUnburntScalars(val_phi, Tu)
    init_scalars_string = "%+.6e,%+.6e,%+.6e" % (pv_init, enth_init, z_init)
    SU2_config_string_c = SU2_config_string.replace("__INIT_FGMVARS__", init_scalars_string)

    SU2_config_string_PIML = SU2_config_string_c 
    SU2_config_string_PIML = SU2_config_string_PIML.replace("__MLP_FILENAMES__", str_PIML)
    SU2_config_string_PIML = SU2_config_string_PIML.replace("__EXTENSION__", "PIML_phi%i" % (val_phi*100))

    SU2_config_string_DF = SU2_config_string_c 
    SU2_config_string_DF = SU2_config_string_DF.replace("__MLP_FILENAMES__", str_DF)
    SU2_config_string_DF = SU2_config_string_DF.replace("__EXTENSION__", "DF_phi%i" % (val_phi*100))

    with open("config_SU2_PIML_phi%i.cfg" % (val_phi*100), "w+") as fid:
        fid.write(SU2_config_string_PIML)
    with open("config_SU2_DF_phi%i.cfg" % (val_phi*100), "w+") as fid:
        fid.write(SU2_config_string_DF)
