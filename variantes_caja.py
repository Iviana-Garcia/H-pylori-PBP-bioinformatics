import sys
aln, pdb = sys.argv[1], sys.argv[2]
cx, cy, cz = map(float, sys.argv[3:6])
h = 11.0
seqs, name = {}, None
for l in open(aln):
    l = l.strip()
    if l.startswith(">"):
        name = l[1:].split()[0]; seqs[name] = []
    elif name:
        seqs[name].append(l)
seqs = {k: "".join(v) for k, v in seqs.items()}
ref_name = [k for k in seqs if "REFERENCE" in k.upper()][0]
ref = seqs[ref_name]
isol = {k: v for k, v in seqs.items() if k != ref_name}
col, n = {}, 0
for i, a in enumerate(ref):
    if a != "-":
        n += 1; col[n] = i
box = set()
for l in open(pdb):
    if l.startswith("ATOM"):
        x, y, z = float(l[30:38]), float(l[38:46]), float(l[46:54])
        if abs(x-cx) <= h and abs(y-cy) <= h and abs(z-cz) <= h:
            box.add(int(l[22:26]))
print("pos\tref\tN_distintos\tvariantes")
tot = 0
for r in sorted(box):
    if r not in col: continue
    c = col[r]; cnt = {}
    for k, s in isol.items():
        if s[c] != ref[c]: cnt[s[c]] = cnt.get(s[c], 0) + 1
    if cnt:
        tot += 1
        print(f"{r}\t{ref[c]}\t{sum(cnt.values())}\t" + ", ".join(f"{a}({v})" for a, v in sorted(cnt.items())))
print(f"# residuos en caja: {len(box)} | con variacion: {tot} | aislamientos: {len(isol)}")
