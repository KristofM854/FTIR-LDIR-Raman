#!/usr/bin/env python3
r"""Strip an Agilent Clarity .sam file down to the particle records.

The pipeline (R/ldir_sam.R) reads only the LDIRParticle records of a .sam:
particle ID, outline and area/width/height. Everything else in the file
(optical and IR images, particle crops, spectra) is not used. This script
copies just those records, byte for byte, into a much smaller file that
R/ldir_sam.R reads exactly like the original. The result is not a valid
Clarity project any more; keep the original file as the raw data.

Usage:  python tools/strip_ldir_sam.py <input.sam> <output.sam>

Windows, where python is not on PATH (PowerShell; the interpreter the pipeline
uses is printed by source("R/utils_python.R"); configure_python() in R):
  & "C:\Program Files\Python314\python.exe" tools\strip_ldir_sam.py "<input.sam>" "<output.sam>"
Write the output next to the LDIR table only once the original is not there:
the pipeline uses the only .sam next to the table.
"""
import hashlib
import struct
import sys

PAT = b"Agilent.Clarity.Models.Data.Analysis.LDIRParticle"


def record_end(buf, p0):
    """End offset of the particle record that starts after the class name
    at p0, decoded as in R/ldir_sam.R; None if it cannot be decoded."""
    i = p0 + 4 + 16                      # field count, GUID
    length, shift = 0, 0
    while True:                          # 7-bit encoded string length
        if i >= len(buf):
            return None
        byte = buf[i]
        i += 1
        length += (byte & 127) << shift
        shift += 7
        if byte < 128:
            break
    if length <= 0 or length > 64:
        return None
    i += length                          # particle ID
    i += 4 + 8 + 8                       # int32, double, 8 bytes
    if i + 8 > len(buf):
        return None
    lo, hi = struct.unpack_from("<iI", buf, i)
    n = lo + 2 ** 32 * hi
    i += 8
    if n < 1 or n > 1e6:
        return None
    end = i + 8 * n + 24                 # outline (float32 x, y), area, width, height
    return end if end <= len(buf) else None


def main(src, dst):
    with open(src, "rb") as f:
        buf = f.read()
    md5 = hashlib.md5(buf).hexdigest()
    out, n_ok, n_bad, start = [], 0, 0, 0
    while True:
        h = buf.find(PAT, start)
        if h < 0:
            break
        end = record_end(buf, h + len(PAT))
        if end is None:
            n_bad += 1
        else:
            out.append(buf[h:end])
            n_ok += 1
        start = h + len(PAT)
    header = ("Particle records only, stripped from %s (%d bytes, MD5 %s) by "
              "strip_ldir_sam.py. Not a Clarity project file.\n"
              % (src.replace("\\", "/").split("/")[-1], len(buf), md5)).encode("ascii", "replace")
    with open(dst, "wb") as f:
        f.write(header)
        for r in out:
            f.write(r)
    size = len(header) + sum(map(len, out))
    print("%d particle records kept, %d not decodable" % (n_ok, n_bad))
    print("%.1f MB -> %.1f kB" % (len(buf) / 1e6, size / 1e3))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
