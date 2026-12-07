#!/usr/bin/env python3
"""Regression fixtures for RabbitBAM-MPI reblock; run with the executable path."""

import gzip
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib
from pathlib import Path


PAYLOAD_LIMIT = 0xFF00


def bgzf(data):
    encoder = zlib.compressobj(wbits=-15)
    body = encoder.compress(data) + encoder.flush()
    header = bytes.fromhex("1f8b08040000000000ff060042430200")
    return (header + struct.pack("<H", len(body) + 25) + body
            + struct.pack("<II", zlib.crc32(data), len(data)))


EOF = bgzf(b"")
TEXT = b"@HD\tVN:1.6\tSO:unknown\n@SQ\tSN:chr1\tLN:1000\n"
HEADER = (b"BAM\x01" + struct.pack("<I", len(TEXT)) + TEXT
          + struct.pack("<II", 1, 5) + b"chr1\x00" + struct.pack("<I", 1000))


def record(name, size=0):
    qname = name.encode("ascii") + b"\x00"
    core = struct.pack("<iiIIIiii", -1, -1, (4680 << 16) | len(qname),
                       4 << 16, 1, -1, -1, 0)
    data = core + qname + b"\x10\xff"  # one base, missing quality
    if size:
        data += b"ZZZ" + b"x" * (size - len(data) - 8) + b"\x00"
    return struct.pack("<I", len(data)) + data


def members(compressed):
    offset = 0
    while offset < len(compressed):
        size = struct.unpack_from("<H", compressed, offset + 16)[0] + 1
        yield gzip.decompress(compressed[offset:offset + size])
        offset += size


class ReblockTest(unittest.TestCase):
    def setUp(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.source = Path(directory.name) / "input.bam"
        self.output = Path(directory.name) / "output.bam"

    def invoke(self, output=None):
        return subprocess.run(
            [str(EXE), "reblock", "-i", str(self.source), "-o", str(output or self.output)],
            capture_output=True, text=True, timeout=30)

    def assert_failure(self, diagnostic):
        result = self.invoke()
        self.assertNotEqual(result.returncode, 0, result.stderr)
        self.assertIn(diagnostic, result.stderr)
        self.assertFalse(self.output.exists())
        self.assertEqual(list(self.output.parent.glob("*.reblock.*")), [])

    def test_split_length_core_and_payload(self):
        first = record("first")
        second = record("second", 32000)
        third = record("third", PAYLOAD_LIMIT)
        raw = HEADER + first + second + third
        cuts = [0, len(HEADER) + 2, len(HEADER) + 3, len(HEADER) + 18,
                len(HEADER) + len(first) + 40, len(HEADER) + len(first) + len(second),
                len(raw)]
        self.source.write_bytes(
            b"".join(bgzf(raw[begin:end]) for begin, end in zip(cuts, cuts[1:])) + EOF)
        result = self.invoke()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("Reblocked 3 BAM records", result.stderr)
        self.assertEqual(list(members(self.output.read_bytes())),
                         [HEADER, first + second, third, b""])

    def test_oversized_record(self):
        large = record("oversized", PAYLOAD_LIMIT + 1)
        self.source.write_bytes(bgzf(HEADER) + bgzf(record("first") + large[:30000])
                                + bgzf(large[30000:]) + EOF)
        self.assert_failure("Record 2 (oversized) needs 65281 bytes")

    def test_incomplete_record_before_eof(self):
        self.source.write_bytes(bgzf(HEADER + record("first") + record("cut")[:-1]) + EOF)
        self.assert_failure("invalid or truncated input")

    def test_missing_eof(self):
        self.source.write_bytes(bgzf(HEADER) + bgzf(record("first")))
        self.assert_failure("complete EOF marker")

    def test_crc_error(self):
        corrupt = bytearray(bgzf(record("corrupt")))
        corrupt[-8] ^= 1
        self.source.write_bytes(bgzf(HEADER) + bgzf(record("first")) + corrupt + EOF)
        self.assert_failure("invalid or truncated input")

    def test_header_only(self):
        self.source.write_bytes(bgzf(HEADER) + EOF)
        result = self.invoke()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(list(members(self.output.read_bytes())), [HEADER, b""])

    def test_does_not_replace_output_or_input(self):
        raw = bgzf(HEADER) + bgzf(record("first")) + EOF
        self.source.write_bytes(raw)
        self.output.write_bytes(b"existing")
        self.assertNotEqual(self.invoke().returncode, 0)
        self.assertEqual(self.output.read_bytes(), b"existing")
        self.assertNotEqual(self.invoke(output=self.source).returncode, 0)
        self.assertEqual(self.source.read_bytes(), raw)


if __name__ == "__main__":
    if len(sys.argv) < 2:
        sys.exit(f"Usage: {sys.argv[0]} path/to/RabbitBAM-MPI [unittest options]")
    EXE = Path(sys.argv.pop(1)).resolve()
    unittest.main()
