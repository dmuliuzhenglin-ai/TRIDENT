# -*- coding: utf-8 -*-
import pandas as pd, numpy as np
R = r"D:\LDAM_Metabolism\results"
pd.set_option("display.width", 200)
for name in ["wp13_steiger", "wp13_reverse_mr", "wp13_power",
             "wp13_meta", "wp13_mvmr", "wp13_radial"]:
    df = pd.read_csv(R + "\\" + name + ".csv")
    print("\n========", name, "========")
    print(df.to_string(index=False, float_format=lambda x: f"{x:.4g}"))
