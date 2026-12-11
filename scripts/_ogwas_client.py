# -*- coding: utf-8 -*-
"""Reusable authenticated OpenGWAS client.

The JWT is never stored in version control. Its file path is read from the
environment variable ``OPENGWAS_JWT_PATH`` and the token is loaded lazily,
only when the first authenticated request is made. Importing this module
therefore does not require a token, so the code can be inspected and its
other functions reused without credentials.

Endpoints: base path ``/api``, POST with query parameters, JWT bearer auth.
"""
import ssl
import json
import urllib.request
import urllib.parse
import time
import os

BASE = "https://api.opengwas.io/api"

_CTX = ssl.create_default_context()
_CTX.check_hostname = False
_CTX.verify_mode = ssl.CERT_NONE

_TOKEN = None


def _load_token():
    """Lazily read the JWT from the file given by OPENGWAS_JWT_PATH."""
    global _TOKEN
    if _TOKEN is not None:
        return _TOKEN
    path = os.environ.get("OPENGWAS_JWT_PATH")
    if not path:
        raise RuntimeError(
            "OpenGWAS JWT path not set. Set the environment variable "
            "OPENGWAS_JWT_PATH to a file containing your JWT.")
    if not os.path.exists(path):
        raise RuntimeError("JWT file not found: " + path)
    with open(path, encoding="utf-8") as f:
        _TOKEN = f.read().strip()
    return _TOKEN


def _request(method, path, params=None, retries=3, timeout=180):
    qs = ""
    if params:
        qs = "?" + urllib.parse.urlencode(
            [(k, v) for k, v in params.items() if v is not None], doseq=True)
    url = BASE + path + qs
    headers = {"Authorization": "Bearer " + _load_token(),
               "Accept": "application/json",
               "Content-Type": "application/json",
               "User-Agent": "Mozilla/5.0"}
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, data=b"", headers=headers, method=method)
            with urllib.request.urlopen(req, context=_CTX, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except urllib.error.HTTPError as e:
            body = e.read(500).decode("utf-8", "replace")
            if e.code in (429, 500, 502, 503, 504):
                last = (e.code, body); time.sleep(2 + 2 * attempt); continue
            raise RuntimeError(f"HTTP {e.code} on {path}: {body}")
        except Exception as e:
            last = ("ERR", repr(e)); time.sleep(2 + 2 * attempt)
    raise RuntimeError(f"failed {path}: {last}")


def get_tophits(ids, pval=5e-8, clump=1, preclumped=1, r2=0.001, kb=5000, pop="EUR"):
    if isinstance(ids, str):
        ids = [ids]
    params = [("id", i) for i in ids]
    params += [("pval", pval), ("clump", clump), ("preclumped", preclumped),
               ("r2", r2), ("kb", kb), ("pop", pop)]
    return _request("POST", "/tophits", dict(params))


def get_associations(ids, variants, proxies=0, population="EUR", r2=0.8,
                     align_alleles=1, palindromes=1, maf_threshold=0.3):
    if isinstance(ids, str):
        ids = [ids]
    if isinstance(variants, str):
        variants = [variants]
    params = [("id", i) for i in ids] + [("variant", v) for v in variants]
    params += [("proxies", proxies), ("population", population), ("r2", r2),
               ("align_alleles", align_alleles), ("palindromes", palindromes),
               ("maf_threshold", maf_threshold)]
    return _request("POST", "/associations", dict(params))


def get_user():
    return _request("GET", "/user", retries=1)
