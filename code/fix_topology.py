import sys, re, pathlib
wdir = pathlib.Path(sys.argv[1])
top = wdir / "topol.top"
ttxt = top.read_text()
if "LIG_atomtypes.itp" in ttxt:
    print("   topology already fixed"); sys.exit(0)
m = re.search(r'^[ \t]*#include[ \t]+"([^"]*LIG\.itp)".*$', ttxt, re.M)
if not m:
    print("   no LIG.itp include — nothing to do"); sys.exit(0)
lig_inc = m.group(1)
lig = wdir / lig_inc
if not lig.exists(): lig = pathlib.Path(lig_inc)
if not lig.exists(): lig = wdir / "LIG.itp"
L = lig.read_text().splitlines(keepends=True)
s = e = None
for i, l in enumerate(L):
    if re.match(r'\s*\[\s*atomtypes\s*\]', l, re.I):
        s = i
        for j in range(i + 1, len(L)):
            if re.match(r'\s*\[', L[j]): e = j; break
        e = e or len(L); break
if s is None:
    print("   no [atomtypes] in LIG.itp — nothing to do"); sys.exit(0)
(lig.parent / "LIG_atomtypes.itp").write_text("".join(L[s:e]))
lig.write_text("".join(L[:s] + L[e:]))
at_inc = lig_inc.replace("LIG.itp", "LIG_atomtypes.itp")
out, done = [], False
for l in ttxt.splitlines(keepends=True):
    out.append(l)
    if not done and "#include" in l and "forcefield.itp" in l:
        out.append(f'#include "{at_inc}"\n'); done = True
if not done: out.insert(0, f'#include "{at_inc}"\n')
top.write_text("".join(out))
print("   topology fixed: ligand [atomtypes] hoisted ->", top)
