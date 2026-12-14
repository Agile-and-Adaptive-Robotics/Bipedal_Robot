"""Safety steps before editing (run once).

1. Copy every file this pass will edit into the gitignored Archive folder.
2. Copy Codex Y7's nine BiW2Lvar+ appendix figures and their alt text into the repository Figures tree.
3. Append one bibliography entry (phase-response method) in binary mode, so no existing byte is decoded.

    D:\\Anaconda\\python.exe -I prep_20261211b.py
"""
import hashlib
import shutil
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
DISS = Path(r"D:\GitHub\Bipedal_Robot\Documentation\Reports and Papers\Dissertation")
DR = DISS / "Draft_ZCode_20261203"
CH = DR / "chapters"
BEFORE = DISS / "Archive" / "zcode_pass_20261211b_before"
Y7 = Path(r"C:\Users\Ben Bolen\Dissertation_Handoff\Advisor_Scoring\Dec11_Dissertation_Y7\Source")

# 1. before-copies
targets = [CH / n for n in ("02-abstract.tex", "10-introduction.tex", "15-background.tex", "30-torque.tex", "50-database.tex",
                            "60-sns.tex", "70-overall.tex", "80-conclusion.tex", "92-AppendixA.tex", "93-AppendixB.tex",
                            "94-AppendixC.tex", "95-AppendixD.tex", "96-AppendixE.tex")] + [DR / "main.tex", DR / "thesis.bib"]
BEFORE.mkdir(parents=True, exist_ok=True)
for f in targets:
    dst = BEFORE / f.name
    if dst.exists():
        print("before-copy exists, kept:", dst.name)
        continue
    shutil.copy2(f, dst)
    same = hashlib.md5(f.read_bytes()).hexdigest() == hashlib.md5(dst.read_bytes()).hexdigest()
    print("before-copy", f.name, f.stat().st_size, "bytes, identical:", same)

# 2. Codex figures
fig_dst = DISS / "Figures" / "95-AppendixD"
fig_src = Y7 / "figs" / "95-AppendixD"
stems = ["biw2l_torso_loading", "biw2l_torso_kinematics", "gait_lumbar_comparison", "lumbar_posterior_push",
         "biw2lvar_ground_loading", "biw2lvar_ground_kinematics", "biw2l_connected_pelvic_kinematics",
         "biw2l_supported_stepping", "biw2l_ground_refined_kinematics"]
for stem in stems:
    for ext in (".pdf", ".alt.txt"):
        src, dst = fig_src / (stem + ext), fig_dst / (stem + ext)
        if not src.exists():
            print("MISSING in Codex folder:", src.name)
            continue
        if dst.exists():
            print("figure exists, kept:", dst.name)
            continue
        shutil.copy2(src, dst)
        print("figure copied", dst.name, dst.stat().st_size, "bytes")

# 3. bibliography entry, binary append
bib = DR / "thesis.bib"
text = bib.read_bytes()
if b"fitzpatrick_prc_2020" in text:
    print("bibliography entry already present")
else:
    entry = (
        "\n\n@inproceedings{fitzpatrick_prc_2020,\n"
        "\tseries = {Lecture {Notes} in {Computer} {Science}},\n"
        "\ttitle = {Robotics {Application} of a {Method} for {Analytically} {Computing} {Infinitesimal} {Phase} {Response} {Curves}},\n"
        "\tvolume = {12413},\n"
        "\tdoi = {10.1007/978-3-030-64313-3_12},\n"
        "\tbooktitle = {Biomimetic and {Biohybrid} {Systems}},\n"
        "\tpublisher = {Springer, Cham},\n"
        "\tauthor = {Fitzpatrick, Marshaun N. and Wang, Yangyang and Thomas, Peter J. and Quinn, Roger D. and Szczecinski, Nicholas S.},\n"
        "\tyear = {2020},\n"
        "\tpages = {104--115},\n"
        "}\n")
    trailing_nl = text.endswith(b"\n")
    with bib.open("ab") as fh:
        fh.write(entry.encode("utf-8") if trailing_nl else ("\n" + entry).encode("utf-8"))
    after = bib.read_bytes()
    print("bibliography: appended entry; previous bytes unchanged:", after[:len(text)] == text,
          "| size", len(text), "->", len(after))
