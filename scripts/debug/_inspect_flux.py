# -*- coding: utf-8 -*-
import pandas as pd
f = r"D:\LDAM_Metabolism\data\processed\scfea_output\microglia_flux.csv"
d = pd.read_csv(f, index_col=0)
print("shape:", d.shape)
print("index head:", d.index[:3].tolist())
print("cols head:", d.columns[:4].tolist())
