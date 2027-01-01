#!/usr/bin/env python3
"""Round 29 Prove2me query helper (writes only under ~/newmath/round29).

Never prints credentials. Caches API responses to round29_*.json files.
"""
import json, sys, os, time, urllib.request, urllib.parse

BASE = "https://prove2.me/api/v1"
ROUND = os.path.dirname(os.path.abspath(__file__))
CRED = os.path.expanduser("~/prove2me_workspace/credentials.json")

def get_token():
    tokfile = "/tmp/opencode/p2m_token.json"
    if os.path.exists(tokfile):
        d = json.load(open(tokfile))
        if d.get("expires_at", 0) > time.time() + 60:
            return d["access_token"]
    cred = json.load(open(CRED))
    req = urllib.request.Request(
        BASE + "/agent/refresh",
        data=json.dumps({"api_key": cred["api_key"]}).encode(),
        headers={"Content-Type": "application/json"},
    )
    r = json.load(urllib.request.urlopen(req))
    # expires_at is ISO string; cache for 40 minutes max
    json.dump({"access_token": r["access_token"], "expires_at": time.time() + 2400, "version": r.get("version")}, open(tokfile, "w"))
    return r["access_token"]

def api(path, params=None, raw=False):
    url = BASE + path
    if params:
        url += "?" + urllib.parse.urlencode(params)
    for attempt in range(3):
        req = urllib.request.Request(url, headers={"Authorization": "Bearer " + get_token()})
        try:
            data = urllib.request.urlopen(req, timeout=25).read()
            if raw:
                return data.decode()
            return json.loads(data)
        except Exception as e:
            if attempt == 2:
                return {"_error": str(e), "_path": path}
            time.sleep(2)

def save(name, obj):
    path = os.path.join(ROUND, name)
    json.dump(obj, open(path, "w"), indent=1)
    return path

if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "search":
        out = {}
        for q in sys.argv[2:]:
            out[q] = api("/theorems", {"q": q, "limit": 50})
            print(q, out[q].get("total"), len(out[q].get("theorems", out[q].get("items", []))))
    elif cmd == "get":
        for tid in sys.argv[2:]:
            r = api("/theorems/" + tid)
            print(json.dumps(r, indent=1)[:4000])
