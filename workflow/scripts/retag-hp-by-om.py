#!/usr/bin/env python
"""Re-gate HP on the ORIGINAL mapq (om tag), not the reset-to-60 live mapq.

These CRAMs were haplotagged with reset_mapq=60 / reset_mapq_before=true, so live
MAPQ is 60 for every mapped read and HP landed on ALL of them. Per read this
re-derives, from the contig name (…haplotype1… -> 1, …haplotype2… -> 2, else none):

    oh = haplotype        (always; "original haplotype")
    HP = haplotype        ONLY when om >= 1; om == 0 -> HP removed (keep oh)

MAPQ is left at 60 (spec: om==0 resets to 60, already 60 -> no-op). BAM in on
stdin, BAM out on stdout:  samtools view -b in.cram | this | samtools view -C ...
"""
import sys

import pysam


def hap_of(ref):
    if ref is None:
        return None
    if "haplotype1" in ref:
        return 1
    if "haplotype2" in ref:
        return 2
    return None


def retag(rec):
    hap = None if rec.is_unmapped else hap_of(rec.reference_name)
    rec.set_tag("oh", hap)  # set_tag(..., None) deletes the tag
    om = rec.get_tag("om") if rec.has_tag("om") else rec.mapping_quality
    rec.set_tag("HP", hap if (hap is not None and om >= 1) else None)
    return rec


def main():
    with pysam.AlignmentFile("-", "rb") as inb, pysam.AlignmentFile(
        "-", "wb", template=inb
    ) as outb:
        for rec in inb.fetch(until_eof=True):
            outb.write(retag(rec))


def _selfcheck():
    class R:  # minimal record stand-in; retag() only touches these members
        def __init__(s, ref, om, unmapped=False):
            s.reference_name, s._t, s.is_unmapped, s.mapping_quality = ref, {"om": om}, unmapped, 60

        def has_tag(s, k):
            return k in s._t

        def get_tag(s, k):
            return s._t[k]

        def set_tag(s, k, v):
            if v is None:
                s._t.pop(k, None)
            else:
                s._t[k] = v

    r = retag(R("SMHT001#1#haplotype1-0000001", 0))   # om==0 -> oh only
    assert r._t.get("oh") == 1 and "HP" not in r._t
    r = retag(R("SMHT001#1#haplotype2-0000047", 5))   # om>=1 -> HP by contig
    assert r._t.get("oh") == 2 and r._t.get("HP") == 2
    r = retag(R("SMHT001#1#haplotype1-0000001", 60))
    assert r._t.get("HP") == 1
    r = retag(R(None, 0, unmapped=True))              # unmapped -> nothing
    assert "oh" not in r._t and "HP" not in r._t
    print("selfcheck ok")


if __name__ == "__main__":
    (_selfcheck if "--selfcheck" in sys.argv else main)()
