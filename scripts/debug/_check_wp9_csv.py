# -*- coding: utf-8 -*-
import pandas as pd
res = r"D:\LDAM_Metabolism\results"
un = pd.read_csv(res + r"\wp9_uncertainty.csv")
print("uncertainty cols:", un.columns.tolist())
print("flip_rate describe:\n", un.flip_rate.describe())
sb = pd.read_csv(res + r"\wp9_simulation_benchmark.csv")
print("\nscenarios:", sb.scenario.unique())
