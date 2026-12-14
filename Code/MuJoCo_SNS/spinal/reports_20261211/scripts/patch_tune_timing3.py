from pathlib import Path
p = Path(r"D:/temp/queue_20261211/combo/tune_timing.py")
s = p.read_text(encoding="utf8")


def sub(old, new):
    global s
    assert s.count(old) == 1, (s.count(old), old[:70])
    s = s.replace(old, new)


sub('''    for g, prefix in DRIVES.items():
        tg = np.array([i for x, i in zip(names, range(len(names))) if any(x.startswith(q) for q in prefix)], int)
        e = np.flatnonzero(np.isin(c.post, tg) & (c.gmax > 0) & (c.reversal > -1.))
        e = np.array([int(i) for i in e if not names[c.pre[i]].startswith(("PF_HUNT_TONIC", "RC_"))], int)
        # the graded synapse opens linearly between the presynaptic voltages e_lo (shut) and e_hi (fully open)
        lo = np.array([c.e_lo[c.post[i], c.pre[i]] for i in e], float)
        hi = np.array([c.e_hi[c.post[i], c.pre[i]] for i in e], float)
        drives[g] = dict(edges=e, mn=tg, pre=np.array([int(c.pre[i]) for i in e], int), lo=lo, hi=hi)''',
    '''    for g, prefix in DRIVES.items():
        for side in ("r", "l"):                       # one group per leg
            tg = np.array([i for x, i in zip(names, range(len(names))) if x.endswith("_" + side) and any(x.startswith(q) for q in prefix)], int)
            e = np.flatnonzero(np.isin(c.post, tg) & (c.gmax > 0) & (c.reversal > -1.))
            e = np.array([int(i) for i in e if not names[c.pre[i]].startswith(("PF_HUNT_TONIC", "RC_"))], int)
            # the graded synapse opens linearly between the presynaptic voltages e_lo (shut) and e_hi (fully open)
            lo = np.array([c.e_lo[c.post[i], c.pre[i]] for i in e], float)
            hi = np.array([c.e_hi[c.post[i], c.pre[i]] for i in e], float)
            drives[g + " " + side] = dict(edges=e, mn=tg, pre=np.array([int(c.pre[i]) for i in e], int), lo=lo, hi=hi)''')
sub('''        for g, dg in drives.items():
            pre = [col[x] for x in dg["pre"]]''',
    '''        for g in DRIVES:
            dg = drives[g + " " + side]
            pre = [col[x] for x in dg["pre"]]''')
p.write_text(s, encoding="utf8")
print("patched")
