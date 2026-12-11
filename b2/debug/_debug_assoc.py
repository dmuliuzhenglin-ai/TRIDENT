# -*- coding: utf-8 -*-
import sys, urllib.request, urllib.parse, ssl, json
sys.path.insert(0, r"D:\LDAM_Metabolism\scripts")
import _ogwas_client as og

def raw(qs):
    url = og.BASE + "/associations?" + qs
    req = urllib.request.Request(url, data=b"", method="POST",
        headers={"Authorization": "Bearer " + og._TOKEN,
                 "Content-Type": "application/json", "User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, context=og._CTX, timeout=120) as r:
        return json.loads(r.read().decode())

# A: single rsid, proxies=0
a = raw(urllib.parse.urlencode([("id", "ieu-b-8"), ("variant", "rs1800562"),
                                 ("proxies", 0)]))
print("A single proxies=0:", [(x["rsid"], x["beta"]) for x in a])

# B: comma-separated single param, proxies=0
b = raw(urllib.parse.urlencode([("id", "ieu-b-8"),
                                 ("variant", "rs1800562,rs855791,rs1525892"),
                                 ("proxies", 0)]))
print("B comma proxies=0:", [(x["rsid"], x["beta"]) for x in b])

# C: multi repeated params, proxies=0
c = raw(urllib.parse.urlencode([("id", "ieu-b-8"), ("variant", "rs1800562"),
                                 ("variant", "rs855791"), ("variant", "rs1525892"),
                                 ("proxies", 0)]))
print("C multi proxies=0:", [(x["rsid"], x["beta"]) for x in c])

# D: multi repeated, proxies=1
d = raw(urllib.parse.urlencode([("id", "ieu-b-8"), ("variant", "rs1800562"),
                                 ("variant", "rs855791"), ("variant", "rs1525892"),
                                 ("proxies", 1)]))
print("D multi proxies=1:", [(x["rsid"], x["beta"]) for x in d])
