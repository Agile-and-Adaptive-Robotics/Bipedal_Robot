"""Torque the MuJoCo port's own muscles give at the reference standing posture, from the saved muscle table.
D:\\Anaconda\\python.exe -I port_torque_from_t1.py"""
import csv
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
HERE = Path(__file__).resolve().parent
rows = [r for r in csv.DictReader(open(HERE / "tables" / "T1_muscles.csv", encoding="utf-8")) if r["side"] == "L"]
tot = {}
for r in rows:
    port = abs(float(r["moment_arm_m"]) * float(r["port_force_full_activation_N"]))
    tot.setdefault(r["pulls_toward"], {})[r["muscle"]] = (round(float(r["moment_arm_m"]), 4), round(float(r["port_force_full_activation_N"]), 0), round(port, 1),
                                                          round(float(r["tension_full_drive_N"]), 0), round(float(r["torque_full_drive_Nm"]), 1))
for k, v in tot.items():
    print("%-16s port %7.1f N m   Li %7.1f N m   ratio %.2f" % (k, sum(x[2] for x in v.values()), sum(x[4] for x in v.values()),
                                                            sum(x[2] for x in v.values()) / sum(x[4] for x in v.values())), v)
