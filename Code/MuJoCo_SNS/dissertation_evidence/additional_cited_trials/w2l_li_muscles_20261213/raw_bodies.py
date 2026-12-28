"""Scratch: raw frame and size tags of the box bodies in Li's project (read-only).
    D:\\Anaconda\\python.exe -I raw_bodies.py <aproj>"""
import sys
import xml.etree.ElementTree as ET

sys.stdout.reconfigure(encoding="utf-8", errors="replace")
root = ET.parse(sys.argv[1]).getroot()


def walk(el, depth=0):
    if el.tag == "RigidBody":
        t = el.findtext("Type")
        nm = el.findtext("Name")
        if t == "Box":
            lm = el.find("LocalMatrix")
            rot = el.findtext("Rotation")
            pos = el.findtext("Position")
            size = {k: (el.find("Size").findtext(k) if el.find("Size") is not None else None) for k in ("Length", "Width", "Height")}
            mat = [x.text for x in lm] if lm is not None else None
            fr = el.findtext("Freeze")
            print("%s%-16s size %s" % ("  " * depth, nm, size))
            print("%s   pos %s rot %s  matrix %s  freeze %s" % ("  " * depth, pos, rot, mat, fr))
    for ch in el:
        walk(ch, depth + 1)


walk(root.find(".//Organism").find("RigidBody"), 0)
