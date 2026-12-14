"""Look up the running-data papers in Ben's Zotero library (read-only) and print their abstracts.

    D:\\Anaconda\\python.exe zotero_lookup.py <query> [query ...]
"""
import json
import sys
import urllib.parse
import urllib.request

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
BASE = "http://127.0.0.1:23119/api/users/0/items"
for q in sys.argv[1:]:
    url = BASE + "?" + urllib.parse.urlencode(dict(q=q, limit=6))
    try:
        req = urllib.request.Request(url, headers={"Accept": "application/json"})
        items = json.load(urllib.request.urlopen(req, timeout=15))
    except Exception as e:  # noqa: BLE001
        print(q, "ERROR", e)
        continue
    print(f"\nquery {q!r}: {len(items)} items")
    for it in items:
        d = it.get("data", {})
        if d.get("itemType") not in ("journalArticle", "conferencePaper", "preprint", "thesis", "report"):
            continue
        print(f"  [{d.get('itemKey')}] {d.get('date', '')[:4]} | " + " ; ".join(c.get("lastName", "") for c in d.get("creators", [])[:6]) + f" | {d.get('title', '')[:140]} | {d.get('publicationTitle', '')} {d.get('volume', '')}({d.get('issue', '')}):{d.get('pages', '')}")
        if d.get("abstractNote"):
            print("     abstract: " + d["abstractNote"][:900])
