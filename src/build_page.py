"""Put the results into the page template and write web/index.html (one file)."""
import json
import os

from logs import RESULTS, ROOT, rows

data = {n: json.load(open(os.path.join(RESULTS, n + ".json"), encoding="utf-8")) for n in ("summary", "examples", "survey")}
data["villages"] = {r["hole"]: r["village"] for r in rows("drill_holes.csv")}
page = open(os.path.join(ROOT, "src", "page.html"), encoding="utf-8").read()
out = page.replace("/*DATA*/null", json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/"))
os.makedirs(os.path.join(ROOT, "web"), exist_ok=True)
open(os.path.join(ROOT, "web", "index.html"), "w", encoding="utf-8").write(out)
print("web/index.html", len(out) // 1024, "KB")
