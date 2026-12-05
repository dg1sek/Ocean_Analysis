# 01_select_stations.py -- Stationsauswahl nach PREREG_stations_long.md (feste Regel, nur Lage und Datenlaenge, keine Werte).
# GHCN-M v4 .dat: ID(11) JAHR(4) ELEMENT(4), dann 12 x [WERT(5) DMFLAG(1) QCFLAG(1) DSFLAG(1)]; WERT in 0,01 C, -9999 = fehlt.
# Werte mit einem QC-Flag (QCFLAG nicht leer) werden als fehlend behandelt.
import sys, csv, collections
base = "data/ghcn_qcf/ghcnm.v4.0.1.20261203/"
def read(path_dat):
    d = {}
    for l in open(path_dat):
        sid = l[0:11]; y = int(l[11:15]); vals = []
        for m in range(12):
            s = 19 + m * 8
            v = int(l[s:s+5]); qc = l[s+6]
            vals.append(None if (v == -9999 or qc != " ") else v / 100.0)
        d.setdefault(sid, {})[y] = vals
    return d
inv = {}
for l in open(base + "ghcnm.tavg.v4.0.1.20261203.qcf.inv"):
    inv[l[0:11]] = (float(l[12:20]), float(l[21:30]), l[38:68].strip())
qcu = read("data/ghcn_qcu/ghcnm.v4.0.1.20261203/ghcnm.tavg.v4.0.1.20261203.qcu.dat")
sel = []
for sid, yy in qcu.items():
    if sid not in inv or sid == "UK000000000": continue
    lat, lon, name = inv[sid]
    if not (35 <= lat <= 72 and -15 <= lon <= 40): continue
    valid = sorted(y for y, v in yy.items() if sum(x is not None for x in v) >= 10)
    if len(valid) >= 230 and valid[0] <= 1800: sel.append((valid[0], sid, name, lat, lon, len(valid), valid[-1]))
sel.sort()
print("ausgewaehlte Stationen:", len(sel))
for s in sel: print("%s %d-%d n=%d lat %.2f lon %.2f %s" % (s[1], s[0], s[6], s[5], s[3], s[4], s[2]))
ids = [s[1] for s in sel]
with open("out/01_selected_stations.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["id", "name", "lat", "lon", "first", "last", "n_valid"])
    for s in sel: w.writerow([s[1], s[2], s[3], s[4], s[0], s[6], s[5]])
def dump(data, path):
    with open(path, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["id", "year", "month", "t"])
        for sid in ids:
            for y, v in sorted(data.get(sid, {}).items()):
                for m, x in enumerate(v):
                    if x is not None: w.writerow([sid, y, m + 1, x])
dump(qcu, "out/01_qcu_long.csv")
qcf = read(base + "ghcnm.tavg.v4.0.1.20261203.qcf.dat")
dump(qcf, "out/01_qcf_long.csv")
