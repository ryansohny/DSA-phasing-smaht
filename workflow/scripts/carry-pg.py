#!/usr/bin/env python3
"""Splice a source file's @PG chain into a freshly realigned stream's header.

`samtools fastq` discards the source header, so minimap2 starts from a bare one
and every upstream @PG (ccs, jasmine, dorado, pbmm2, ...) is lost. Run as the
CMD of `samtools reheader -c`: the new header arrives on stdin, the source
alignment file is argv[1], and the merged header goes to stdout.

Source IDs are kept verbatim unless they would collide with an ID already in the
new header, in which case only that one is suffixed `.src` (ID and the PP: refs
pointing at it). Duplicate @PG IDs are not merely untidy: htslib appends its own
@PG once per *leaf* of the PP graph, so an ambiguous ID makes every later
samtools step multiply the header instead of adding one line.

The source chain is emitted first and the new chain's root is given a PP: onto
the source's last @PG, leaving a single chain with one leaf.
"""
import subprocess
import sys


def tags(line):
    return line.rstrip("\n").split("\t")


def pg_id(line):
    return next((t[3:] for t in tags(line)[1:] if t.startswith("ID:")), None)


def main():
    new = sys.stdin.read().splitlines()
    src = subprocess.run(
        ["samtools", "view", "-H", sys.argv[1]],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.splitlines()

    src_pg = [l for l in src if l.startswith("@PG")]
    seen = {pg_id(l) for l in new if l.startswith("@PG")}

    rename = {}
    for line in src_pg:
        sid = pg_id(line)
        if sid in seen:
            new_id = f"{sid}.src"
            n = 0
            while new_id in seen:
                n += 1
                new_id = f"{sid}.src{n}"
            rename[sid] = new_id
        seen.add(rename.get(sid, sid))

    def remap(line):
        out = []
        for t in tags(line):
            if t[:3] in ("ID:", "PP:") and t[3:] in rename:
                t = t[:3] + rename[t[3:]]
            out.append(t)
        return "\t".join(out)

    src_pg = [remap(l) for l in src_pg]
    # ponytail: the source's terminal @PG is taken to be its last line, which
    # holds for anything samtools/pbmm2 wrote. Walk the PP graph if that breaks.
    terminal = pg_id(src_pg[-1]) if src_pg else None

    linked, done = [], False
    for line in new:
        if (
            not done
            and terminal
            and line.startswith("@PG")
            and not any(t.startswith("PP:") for t in tags(line))
        ):
            line = f"{line}\tPP:{terminal}"
            done = True
        linked.append(line)

    at = next((i for i, l in enumerate(linked) if l.startswith("@PG")), len(linked))
    sys.stdout.write("\n".join(linked[:at] + src_pg + linked[at:]) + "\n")


if __name__ == "__main__":
    main()
