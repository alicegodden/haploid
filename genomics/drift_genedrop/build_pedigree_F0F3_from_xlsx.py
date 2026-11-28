import sys
# Build pedigree_F0F3.csv (for genedrop_F3_drift.R) from python/pedigree/plotpedigree/simple_pedigree_with_files_dec.xlsx
# Usage: python build_pedigree_F0F3_from_xlsx.py path/to/simple_pedigree_with_files_dec.xlsx
import openpyxl, collections, csv
wb = openpyxl.load_workbook(sys.argv[1] if len(sys.argv) > 1 else 'simple_pedigree_with_files_dec.xlsx', read_only=True)
rows = [r for r in list(wb.worksheets[0].iter_rows(values_only=True))[1:] if r[4]]
f1 = [r for r in rows if r[4] == 'F1']; f2 = [r for r in rows if r[4] == 'F2']; f3 = [r for r in rows if r[4] == 'F3']

def majority(pairs):
    pairs = [p for p in pairs if p[0] or p[1]]
    return collections.Counter(pairs).most_common(1)[0][0] if pairs else (None, None)

f1fam = {c: majority([(r[2], r[3]) for r in f1 if r[1] == c]) for c in set(r[1] for r in f1)}
f1fam.update({'C45': ('F18', 'M5'), 'L45': ('F18', 'M5')})           # from the HTML pedigree (no sequenced fish)
f2fam = {r[1]: (r[2], r[3]) for r in f2}
trt = lambda c: 'SAT' if c.startswith('C') else 'LAT'

ped = {}            # id -> (sire, dam, gen, trt, sampled)
def founder(i):
    if i not in ped: ped[i] = ('0', '0', 0, 'NA', False)
    return i
def f0_parent(x, role, child):
    return founder(x if x else f'unknown_{role}_of_{child}')
def f1_fish(code, role):           # F1 fish from family `code` used as a parent of an F2 family
    i = f'{code}_{role}'
    if i not in ped:
        m, f = f1fam[code]
        ped[i] = (f0_parent(f, 'sire', code), f0_parent(m, 'dam', code), 1, trt(code), False)
    return i
def f2_fish(code, role):
    i = f'{code}_{role}'
    if i not in ped:
        m, f = f2fam[code]
        ped[i] = (f1_fish(f, 'sire'), f1_fish(m, 'dam'), 2, trt(code), False)
    return i

for r in f1:   # sequenced F1 fish, with their own recorded parents (family majority if missing)
    m, f = (r[2], r[3]) if (r[2] or r[3]) else f1fam[r[1]]
    if r[1] in ('C25', 'L25'): m, f = r[2], r[3]
    ped[r[0]] = (f0_parent(f, 'sire', r[1]), f0_parent(m, 'dam', r[1]), 1, trt(r[1]), True)
for r in f3:
    ped[r[0]] = (f2_fish(r[3], 'sire'), f2_fish(r[2], 'dam'), 3, trt(r[1]), True)

with open('pedigree_F0F3.csv', 'w', newline='') as fh:
    w = csv.writer(fh); w.writerow(['id', 'sire', 'dam', 'generation', 'treatment', 'sampled'])
    for i, (s, d, g, t, smp) in sorted(ped.items(), key=lambda x: x[1][2]):
        w.writerow([i, s, d, g, t, 'TRUE' if smp else 'FALSE'])
c = collections.Counter((v[2], v[3], v[4]) for v in ped.values())
for k in sorted(c, key=str): print(k, c[k])
print('total', len(ped))
