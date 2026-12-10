from su2dataminer.config import Config_FGM
from su2dataminer.manifold import TrainMLP_FGM
import os

alpha_expo = -2.7926787759794580e+00
lr_decay = +9.8773593391835213e-01
batch_expo = 5
NN = 7*[11]
alpha = "swish"
c = Config_FGM("su2dm_config_PIML.cfg")

for iGroup in [9]:#range(c.GetNMLPOutputGroups()):
   
    T = TrainMLP_FGM(c, iGroup)
    T.SetTrainHardware("CPU",0)
    T.SetAlphaExpo(alpha_expo)
    T.SetLRDecay(lr_decay)
    T.SetActivationFunction(alpha)
    T.SetHiddenLayers(NN)
    T.SetSaveDir(os.getcwd()+"/MLP_PINN/")
    T.EnableBCLoss(True)
    T.CommenceTraining()
    c.UpdateMLPHyperParams(T)
    c.SaveConfig()

# # # c.SetConfigName("su2dm_config_DF")
# c = Config_FGM("su2dm_config_DF.cfg")
# for iGroup in [9]:#range(c.GetNMLPOutputGroups()):
#     T = TrainMLP_FGM(c, iGroup)
#     T.SetTrainHardware("CPU",1)
#     T.SetAlphaExpo(alpha_expo)
#     T.SetLRDecay(lr_decay)
#     T.SetActivationFunction(alpha)
#     T.SetHiddenLayers(NN)
#     T.SetSaveDir(os.getcwd()+"/MLP_DF/")
#     T.EnableBCLoss(False)
#     T.CommenceTraining()
#     c.UpdateMLPHyperParams(T)
#     c.SaveConfig()
