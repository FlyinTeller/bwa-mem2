#!/usr/bin/env python3
"""Write a file in BGZF format (as bgzip does): make_bgzf.py IN OUT [block_bytes]

IN may be gzip-compressed. For tests on machines without bgzip.
"""
import gzip, struct, sys, zlib


def block(data):
    c = zlib.compressobj(6, zlib.DEFLATED, -15)
    body = c.compress(data) + c.flush()
    bsize = len(body) + 25
    return (b"\x1f\x8b\x08\x04\x00\x00\x00\x00\x00\xff\x06\x00BC\x02\x00" + struct.pack("<H", bsize)
            + body + struct.pack("<II", zlib.crc32(data) & 0xffffffff, len(data)))


def main():
    src, dst = sys.argv[1], sys.argv[2]
    size = int(sys.argv[3]) if len(sys.argv) > 3 else 0xff00
    with open(src, "rb") as f:
        magic = f.read(2)
    f = gzip.open(src, "rb") if magic == b"\x1f\x8b" else open(src, "rb")
    with open(dst, "wb") as out:
        while True:
            data = f.read(size)
            if not data:
                break
            out.write(block(data))
        out.write(block(b""))   # end-of-file marker


if __name__ == "__main__":
    main()
