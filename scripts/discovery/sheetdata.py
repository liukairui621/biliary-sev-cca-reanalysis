"""Read selected public discovery worksheet columns by exact Excel coordinates."""
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

ROW = re.compile(rb"<row(?=[\s>])[^>]*>.*?</row>", re.S)
CELL = re.compile(rb"<c(?=[\s>])([^>]*?)(?:/>|>(.*?)</c>)", re.S)
COL = re.compile(rb'\br="([A-Z]+)\d+"')
VAL = re.compile(rb"<v>(.*?)</v>", re.S)
INLINE = re.compile(rb"<t(?:\s[^>]*)?>(.*?)</t>", re.S)

class Workbook:
    def __init__(self, path: Path):
        self.zip = ZipFile(path)
        self.strings = []
        if "xl/sharedStrings.xml" in self.zip.namelist():
            root = ET.fromstring(self.zip.read("xl/sharedStrings.xml"))
            self.strings = ["".join(t.text or "" for t in si.findall(".//{*}t")) for si in root]
        wb = ET.fromstring(self.zip.read("xl/workbook.xml"))
        rels = ET.fromstring(self.zip.read("xl/_rels/workbook.xml.rels"))
        target = {x.attrib["Id"]: x.attrib["Target"] for x in rels}
        self.sheets = {}
        for s in wb.findall(".//{*}sheet"):
            relation = next(v for k, v in s.items() if k.endswith("}id"))
            member = target[relation]
            self.sheets[s.attrib["name"]] = member.lstrip("/") if member.startswith("/") else "xl/" + member

    def rows(self, name):
        with self.zip.open(self.sheets[name]) as f:
            carry = b""
            while chunk := f.read(1 << 20):
                carry += chunk
                end = carry.rfind(b"</row>")
                if end >= 0:
                    end += 6
                    yield from ROW.findall(carry[:end])
                    carry = carry[end:]

    def cells(self, row, only=None, limit=None):
        values = {}
        for i, m in enumerate(CELL.finditer(row)):
            if limit is not None and i >= limit:
                break
            attrs, body = m.groups()
            coord = COL.search(attrs)
            if coord is None:
                continue
            col = coord[1].decode()
            if only is not None and col not in only:
                continue
            v = VAL.search(body or b"")
            if b't="inlineStr"' in attrs:
                values[col] = "".join(x.decode() for x in INLINE.findall(body or b""))
            elif v:
                values[col] = self.strings[int(v[1])] if b't="s"' in attrs else v[1].decode()
            else:
                values[col] = ""
        return values
