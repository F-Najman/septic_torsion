# fields7.py -- LMFDB identification of the four septic fields of Table 5 of the paper (the fields of the curves
# with torsion Z/25, Z/33, Z/36 and Z/36 of independent/examples7.m).  For each defining polynomial we compute the
# PARI polredabs polynomial (the LMFDB normal form), the discriminant and the signature, look the polynomial up in
# nf_fields on the LMFDB mirror, and list all the septic fields in the LMFDB with the same absolute discriminant.
import re
import psycopg2
from sage.all import pari, QQ, PolynomialRing, NumberField

R = PolynomialRing(QQ, "x"); x = R.gen()
fields = [(25, x**7 + x**6 - x**5 - x**4 + x**2 + x - 1, "7.1.184607.1"),
          (33, x**7 - 6*x**6 + 9*x**5 - 5*x**3 - x + 1, "7.3.792873.1"),
          (36, x**7 - x**6 + 2*x**5 - 4*x**4 + 3*x**3 + 2*x**2 - 2*x + 1, "7.1.1609956.1"),
          (36, x**7 - 2*x**6 + 4*x**5 - x**4 - 8*x**3 + 2*x**2 + 5*x + 1, "7.3.3192732.1")]
discs = [int(d) for d in re.findall(r"disc\(K\)=(-?\d+)", open("independent/logs/examples.log").read())]
conn = psycopg2.connect(host="devmirror.lmfdb.xyz", dbname="lmfdb", user="lmfdb", password="lmfdb", connect_timeout=60)
cur = conn.cursor()
for (N, f, paper_label), disc in zip(fields, discs):
    pr = pari(f).polredabs()
    coeffs = [int(c) for c in pr.Vec()][::-1]          # constant term first, as in LMFDB
    D = int(pari(pr).nfdisc())
    r1, r2 = NumberField(R(str(pr)), "a").signature()
    cur.execute("select label from nf_fields where coeffs = %s::numeric[]", (coeffs,))
    rows = cur.fetchall()
    lab = rows[0][0] if rows else None
    cur.execute("select label from nf_fields where degree = 7 and disc_abs = %s order by label", (abs(D),))
    same = [r[0] for r in cur.fetchall()]
    print("FIELDLMFDB N=%d: polredabs %s ; disc %d (examples.log %d) ; signature (%d,%d) ; LMFDB %s ; septic fields with |disc| %d: %s"
          % (N, pr, D, disc, r1, r2, lab, abs(D), same))
    assert D == disc and lab == paper_label
print("FIELDS7_DONE")
