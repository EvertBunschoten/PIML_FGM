from su2dataminer.config import Config_FGM

c = Config_FGM()
c.SetConfigName("su2dm_config_PIML")
c.SetReactionMechanism("stanford.yaml")

c.SetFuelDefinition(["H2"], [1.0])
c.SetTransportModel("multicomponent")
c.SetAverageLewisNumbers(0.5, 300)
c.SetLookUpVariables([])
c.DefineMixtureStatus(False)
c.SetUnbTempBounds(300, 800)
c.SetNpTemp(30)
c.SetMixtureBounds(0.2, 6.0)
c.SetNpMix(30)

c.PrintBanner()
c.SaveConfig()

c.SetConfigName("su2dm_config_DF")
c.SaveConfig()