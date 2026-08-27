"""Summarise scratch/entire2_scan_out.txt: envelope of max_n r^{(M)}(n) by block of M."""
import re, sys
rows=[]
for L in open('/home/ethos/Math/operator_theory/scratch/entire2_scan_out.txt'):
    m=re.match(r"M=\s*(\d+)\s+max_r<=\s*([\d.]+)\s+at n-M=\s*(\d+)", L)
    if m: rows.append((int(m.group(1)), float(m.group(2)), int(m.group(3))))
rows.sort()
print("scanned M values: %d  (range %d..%d; step 1 up to 400, step 3 above)" % (len(rows), rows[0][0], rows[-1][0]))
tot=max(rows, key=lambda r:r[1])
print("GLOBAL max over scan: max_n r^{(M)}(n) <= %.4f at M=%d, n-M=%d" % (tot[1], tot[0], tot[2]))
print("\nenvelope (running max of max_n r) by block:")
for lo in range(0, rows[-1][0]+1, 50):
    blk=[r for r in rows if lo<=r[0]<lo+50]
    if not blk: continue
    b=max(blk, key=lambda r:r[1])
    print("  M in [%3d,%3d): block max <= %9.4f at M=%3d (n-M=%d)" % (lo, lo+50, b[1], b[0], b[2]))
print("\ntop 8 M by max_n r:")
for M,v,a in sorted(rows, key=lambda r:-r[1])[:8]:
    print("  M=%4d  r<=%9.4f  n-M=%d  (M %s)" % (M, v, a, "odd" if M%2 else "even"))
print("\n#M with max_n r > 933 : %d   (of %d scanned)" % (sum(1 for r in rows if r[1]>933), len(rows)))
print("argmax offsets seen at the block maxima:", sorted({a for _,_,a in sorted(rows,key=lambda r:-r[1])[:30]}))
