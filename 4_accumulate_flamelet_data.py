from su2dataminer.config import Config_FGM
from su2dataminer.process_data import FlameletConcatenator


c = Config_FGM("su2dm_config_DF.cfg")

D = FlameletConcatenator(c)
D.SetNFlameletNodes(32)
D.IgnoreMixtureBounds(True)
D.ConcatenateFlameletData()
D.CollectBoundaryData()
