"""Arsenic near the study area in the BGS/DPHE National Hydrochemical Survey (1998-99).

python src/survey.py NationalSurveyData.csv
Get the file from https://www.bgs.ac.uk/groundwater/quality/groundwater-and-health/arsenic-contamination-of-groundwater/bangladesh-reports/
"""
import csv
import json
import math
import os
import statistics
import sys

from logs import RESULTS

text = open(sys.argv[1], encoding="latin-1").read().splitlines()
start = next(i for i, l in enumerate(text) if "WELL_DEPTH" in l)
wells = []
for r in csv.DictReader(text[start:]):
    try:
        km = math.hypot((float(r["LONG_DEG"]) - 90.7437) * 102.2, (float(r["LAT_DEG"]) - 23.3390) * 110.8)
        wells.append((km, float(r["WELL_DEPTH"]), float(r["As"].replace("<", ""))))
    except ValueError:
        pass
out = {}
for name, near, a, b in (("shallow_15km", 15, 0, 38), ("deeper_15km", 15, 38, 100), ("shallow_40km", 40, 0, 38), ("deeper_40km", 40, 38, 100), ("deep_40km", 40, 150, 999)):
    v = [x for d, z, x in wells if d < near and a <= z < b]
    out[name] = dict(n=len(v), above_50=sum(x > 50 for x in v), median=statistics.median(v))
json.dump(out, open(os.path.join(RESULTS, "survey.json"), "w"), indent=1)
print(out)
