#!/usr/bin/env python3
"""Verify the 1563-point cap in PG(5,11): distinctness, no three collinear,
and completeness (secants cover all 177156 points). Stdlib only."""
import sys, hashlib
if not __debug__: raise SystemExit('Run with assertions enabled')

Q = 11
INV = [0, 1, 6, 4, 3, 9, 2, 8, 7, 5, 10]
POW11 = [11**5, 11**4, 11**3, 11**2, 11, 1]

def norm_id(v):
    for x in v:
        if x:
            inv = INV[x]
            return sum(((y * inv) % Q) * w for y, w in zip(v, POW11))
    raise ValueError("zero vector")

def main(path="cap_pg511_1563.txt"):
    raw = open(path, "rb").read()
    lf = raw.replace(b"\r\n", b"\n")
    print("sha256 (raw):", hashlib.sha256(raw).hexdigest())
    print("sha256 (LF) :", hashlib.sha256(lf).hexdigest())
    pts = [tuple(map(int, l.split())) for l in lf.decode().splitlines() if l.strip()]
    assert all(len(p) == 6 and all(0 <= x < Q for x in p) for p in pts), "bad coords"
    canon = [0] * (Q**6)
    for idx in range(1, Q**6):
        x = idx
        d5 = x % 11; x //= 11
        d4 = x % 11; x //= 11
        d3 = x % 11; x //= 11
        d2 = x % 11; x //= 11
        d1 = x % 11; d0 = x // 11
        for d in (d0, d1, d2, d3, d4, d5):
            if d:
                inv = INV[d]
                canon[idx] = (((((d0*inv)%11)*11 + (d1*inv)%11)*11 + (d2*inv)%11)*11
                              + (d3*inv)%11)*121 + ((d4*inv)%11)*11 + (d5*inv)%11
                break
    ids = [norm_id(p) for p in pts]
    in_cap = bytearray(Q**6)
    for cid in ids:
        in_cap[cid] = 1
    distinct = sum(in_cap)
    print("points listed", len(pts), "distinct projective", distinct)
    assert distinct == len(pts), "duplicate projective points"
    covered = bytearray(in_cap)
    ordered = sorted(zip(ids, pts))
    bad = 0
    secants = 0
    for i, (id_p, p) in enumerate(ordered):
        p0, p1, p2, p3, p4, p5 = p
        for id_q, q in ordered[i+1:]:
            secants += 1
            q0, q1, q2, q3, q4, q5 = q
            for t in range(1, Q):
                idx = (((((p0 + t*q0)%11)*11 + (p1 + t*q1)%11)*11 + (p2 + t*q2)%11)*11
                       + (p3 + t*q3)%11)*121 + ((p4 + t*q4)%11)*11 + (p5 + t*q5)%11
                r = canon[idx]
                if in_cap[r]:
                    bad += 1
                covered[r] = 1
    total_pg = (Q**6 - 1) // (Q - 1)
    cov_count = sum(covered)
    print("secants checked", secants, "collinear triples (x3)", bad)
    print(f"points covered {cov_count}/{total_pg}", "COMPLETE" if cov_count == total_pg else "INCOMPLETE")
    print("CAP OK" if bad == 0 else "NOT A CAP")
    return 0 if bad == 0 else 1

if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "cap_pg511_1563.txt"))
