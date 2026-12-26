"""Does the table GPT sent hold the same rows as the one whose sha256 he published before the blind run?

    python3 -I rebuild_order.py EXPECTED.tsv

His round-30 message gave e999587e... for a table he then held back. His round-31 message says that file is no longer
available to him and sends a rebuilt one with another sha256. This script only reorders the lines of the rebuilt file:
header first, then all rows of the (-) strand, then all rows of the (+) strand, each in the order they already have.
If the result has the old sha256, the two files hold the same bytes line for line.
"""
import hashlib
import sys

PUBLISHED = "e999587ef3e56a1994985305386fbfad8fc38338acb7b058091cac34624c06d9"

data = open(sys.argv[1], "rb").read()
header, *rows = data.split(b"\n")
assert rows[-1] == b""
rows = rows[:-1]
reordered = [r for strand in (b"minus", b"plus") for r in rows if r.split(b"\t")[1] == strand]
assert len(reordered) == len(rows)
digest = hashlib.sha256(b"\n".join([header, *reordered]) + b"\n").hexdigest()
print("rows:", len(rows))
print("as sent  :", hashlib.sha256(data).hexdigest())
print("reordered:", digest)
print("published:", PUBLISHED)
print("SAME CONTENT" if digest == PUBLISHED else "DIFFERENT")
