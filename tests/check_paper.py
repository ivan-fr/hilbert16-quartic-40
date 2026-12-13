"""Check the numerical table and the exact input printed in the PDF."""
from pathlib import Path
from subprocess import check_output
import sys
import unicodedata

text = check_output(["pdftotext", "-layout", sys.argv[1], "-"], text=True)
text = unicodedata.normalize("NFKC", text).replace("‐", "-").replace("−", "-")
rows = [line.split() for line in text.splitlines()]
bounds = [line.split() for line in Path("data/bounds.tsv").read_text().splitlines()]
numbers = Path("data/params.txt").read_text().split() + Path("data/remote.txt").read_text().split()
assert len(bounds) == 11 and len(numbers) == 24
blocks = [[[n] for n in numbers]]
if Path(sys.argv[1]).stem == "explicit":
    for key, value in [line.split() for line in Path("data/witness.tsv").read_text().splitlines()][:3]:
        assert f"{key} = {value}" in " ".join(text.split())
    assert "Reproducing the certificate" in text
else:
    blocks.append(bounds)
for block in blocks:
    pos = rows.index(block[0])
    assert [row for row in rows[pos:] if row][:len(block)] == block
print(sys.argv[1], "matches its numerical inputs.")
