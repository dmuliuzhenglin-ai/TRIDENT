# -*- coding: utf-8 -*-
import pandas as pd
p = r"D:\LDAM_Metabolism\data\raw\GSE343704\GSE343704_RNAseq_FPKM_matrix.txt.gz"
df = pd.read_csv(p, sep="\t", nrows=5)
print(df.shape)
print(list(df.columns))
print(df.head().to_string())
full = pd.read_csv(p, sep="\t")
print("full shape", full.shape)
print("first col sample:", full.iloc[:3, 0].tolist())
