"""Extract a PDF's text to a text file, one line per page paragraph (read only)."""
import sys
import fitz

doc = fitz.open(sys.argv[1])
out = open(sys.argv[2], "w", encoding="utf-8")
for i, page in enumerate(doc):
    out.write(f"\n\n===== PAGE {i + 1} =====\n")
    out.write(page.get_text("text"))
print(len(doc), "pages ->", sys.argv[2])
