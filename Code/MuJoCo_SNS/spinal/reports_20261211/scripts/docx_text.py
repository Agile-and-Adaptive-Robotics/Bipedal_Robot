"""Extract the text of a Word file (docx or docm) to a text file. Arguments: source, destination. Read only."""
import re
import sys
import zipfile

with zipfile.ZipFile(sys.argv[1]) as z:
    xml = z.read("word/document.xml").decode("utf8")
paras = re.findall(r"<w:p[ >].*?</w:p>", xml, flags=re.S)
lines = []
for p in paras:
    text = "".join(re.findall(r"<w:t(?: [^>]*)?>([^<]*)</w:t>", p))
    if text.strip():
        lines.append(text)
open(sys.argv[2], "w", encoding="utf8").write("\n".join(lines))
print(len(lines), "paragraphs ->", sys.argv[2])
