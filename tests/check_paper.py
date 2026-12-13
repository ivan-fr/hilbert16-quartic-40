"""Check the numerical table and the exact input printed in the PDF."""
from pathlib import Path
from subprocess import check_output
import sys

text = check_output(["pdftotext", "-layout", sys.argv[1], "-"], text=True)
rows = [line.replace("−", "-").split() for line in text.splitlines()]
bounds = [line.split() for line in Path("data/bounds.tsv").read_text().splitlines()]
numbers = Path("data/params.txt").read_text().split() + Path("data/remote.txt").read_text().split()
assert len(bounds) == 11 and len(numbers) == 24
for block in [bounds, [[n] for n in numbers]]:
    pos = rows.index(block[0])
    assert [row for row in rows[pos:] if row][:len(block)] == block
print("PDF matches 11 enclosures and 24 input decimals.")
