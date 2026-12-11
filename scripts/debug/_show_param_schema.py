# -*- coding: utf-8 -*-
import json
spec = json.load(open(r"D:\LDAM_Metabolism\data\reference\opengwas_swagger.json"))
for path in ("/tophits", "/associations", "/ld/clump"):
    node = spec["paths"][path]["post"]
    print("\n###", path)
    for prm in node["parameters"]:
        if isinstance(prm, dict) and "$ref" in prm:
            ref = prm["$ref"].split("/")[-1]
            prm = spec["parameters"].get(ref, {})
        print(json.dumps({k: prm.get(k) for k in
              ("name", "in", "required", "type", "collectionFormat", "default", "items")},
              ensure_ascii=False))
