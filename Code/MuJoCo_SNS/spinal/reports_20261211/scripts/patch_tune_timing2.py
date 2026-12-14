from pathlib import Path
p = Path(r"D:/temp/queue_20261211/combo/tune_timing.py")
s = p.read_text(encoding="utf8")
old = '''    value = float(np.mean([x["miss"] + x["spill"] for x in parts.values()])) if parts else 9.'''
new = '''    K["last"] = dict(z=z, t=t, on=on, T=T)          # kept for diagnostics
    value = float(np.mean([x["miss"] + x["spill"] for x in parts.values()])) if parts else 9.'''
assert s.count(old) == 1
p.write_text(s.replace(old, new), encoding="utf8")
print("patched")
