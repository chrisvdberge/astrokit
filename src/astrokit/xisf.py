"""Small reader/writer for monolithic XISF images (PixInsight's format)."""
import re, struct, zlib
from xml.sax.saxutils import quoteattr
import numpy as np

DT = {"Float32": "<f4", "Float64": "<f8", "UInt8": "u1", "UInt16": "<u2", "UInt32": "<u4"}


def header(path):
    with open(path, "rb") as fh:
        if fh.read(8) != b"XISF0100":
            raise ValueError(f"{path}: not a monolithic XISF file")
        n = struct.unpack("<I", fh.read(4))[0]
        fh.read(4)
        return fh.read(n).decode("utf8", "replace")


def _image_tag(xml):
    m = re.search(r"<Image\b[^>]*>", xml)
    if not m:
        raise ValueError("no image in XISF file")
    return dict(re.findall(r'([\w:]+)="([^"]*)"', m.group(0)))


def shape(path):
    """(channels, height, width)"""
    w, h, c = map(int, _image_tag(header(path))["geometry"].split(":"))
    return c, h, w


def read(path):
    """Return the first image as float32, shape (channels, height, width), integers scaled to 0-1."""
    t = _image_tag(header(path))
    w, h, c = map(int, t["geometry"].split(":"))
    if t.get("byteOrder", "little") != "little":
        raise ValueError(f"{path}: big-endian data is not supported")
    if t["sampleFormat"] not in DT:
        raise ValueError(f"{path}: sample format {t['sampleFormat']} is not supported")
    loc = t["location"].split(":")
    if loc[0] != "attachment":
        raise ValueError(f"{path}: only attached image data is supported")
    dt, pos, size = np.dtype(DT[t["sampleFormat"]]), int(loc[1]), int(loc[2])
    normal = t.get("pixelStorage", "Planar").lower() == "normal"
    shp = (h, w, c) if normal else (c, h, w)
    if "compression" in t:
        a = np.frombuffer(_decompress(path, pos, size, t), dt).reshape(shp)
    else:
        a = np.memmap(path, dtype=dt, mode="r", offset=pos, shape=shp)
    if normal:
        a = a.transpose(2, 0, 1)
    out = np.array(a, dtype="f4", order="C")
    if dt.kind == "u":
        out /= np.iinfo(dt).max
    return out


def _decompress(path, pos, size, t):
    if "subblocks" in t:
        raise ValueError(f"{path}: compression sub-blocks are not supported; re-save uncompressed")
    p = t["compression"].split(":")
    with open(path, "rb") as fh:
        fh.seek(pos)
        raw = fh.read(size)
    n, codec = int(p[1]), p[0].replace("+sh", "")
    if codec == "zlib":
        d = zlib.decompress(raw)
    elif codec in ("lz4", "lz4hc"):
        import lz4.block
        d = lz4.block.decompress(raw, uncompressed_size=n)
    else:
        raise ValueError(f"{path}: compression {codec} is not supported; re-save uncompressed")
    if "+sh" in p[0]:
        k = int(p[2])
        d = np.frombuffer(d, "u1").reshape(k, -1).T.tobytes()
    return d


def write(path, a, keywords=()):
    """Write (h,w), (1,h,w) or (3,h,w) as 32-bit float. keywords: (name, value, comment) tuples."""
    a = np.asarray(a, "<f4")
    if a.ndim == 2:
        a = a[None]
    c, h, w = a.shape
    kw = "".join(f'<FITSKeyword name={quoteattr(str(k))} value={quoteattr(str(v))} comment={quoteattr(str(m))}/>' for k, v, m in keywords)
    space = "RGB" if c == 3 else "Gray"
    pos = 4096
    while True:
        xml = ('<?xml version="1.0" encoding="UTF-8"?><xisf version="1.0" xmlns="http://www.pixinsight.com/xisf">'
               f'<Image id="image" geometry="{w}:{h}:{c}" sampleFormat="Float32" bounds="0:1" colorSpace="{space}" '
               f'pixelStorage="Planar" location="attachment:{pos}:{a.nbytes}">{kw}</Image>'
               '<Metadata><Property id="XISF:CreatorApplication" type="String">astrokit</Property></Metadata></xisf>').encode()
        if len(xml) + 16 <= pos:
            break
        pos *= 2
    with open(path, "wb") as fh:
        fh.write(b"XISF0100" + struct.pack("<II", len(xml), 0) + xml)
        fh.write(b"\0" * (pos - 16 - len(xml)))
        a.tofile(fh)
