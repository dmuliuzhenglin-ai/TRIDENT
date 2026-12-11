# -*- coding: utf-8 -*-
import json
info = json.load(open(r"D:\LDAM_Metabolism\data\reference\opengwas_gwasinfo.json"))
for i in ("ieu-a-1073", "ieu-a-1074"):
    print(i, json.dumps(info[i], ensure_ascii=False, indent=1))
