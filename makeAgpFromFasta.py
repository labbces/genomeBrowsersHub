#!/usr/bin/env python3

import argparse
import re


def read_fasta(filename):
    """Read one FASTA sequence at a time."""

    name = None
    sequence = []

    with open(filename) as handle:
        for line in handle:
            line = line.strip()

            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(sequence)

                name = line[1:].split()[0]
                sequence = []

            elif name is not None:
                sequence.append(line)

        if name is not None:
            yield name, "".join(sequence)


def write_agp(name, sequence, outfile, min_gap):
    """Generate AGP records for a sequence."""

    pattern = re.compile(r"[Nn]{%d,}" % min_gap)

    part_number = 1
    component_number = 1
    pos = 0

    for gap in pattern.finditer(sequence):

        gap_start = gap.start()
        gap_end = gap.end()

        # Sequence component preceding the gap
        if gap_start > pos:

            component_length = gap_start - pos
            component_id = f"{name}_part{component_number:05d}"

            print(
                name,
                pos + 1,
                gap_start,
                part_number,
                "W",
                component_id,
                1,
                component_length,
                "+",
                sep="\t",
                file=outfile
            )

            component_number += 1
            part_number += 1

        # Gap
        print(
            name,
            gap_start + 1,
            gap_end,
            part_number,
            "N",
            gap_end - gap_start,
            "contig",
            "no",
            "na",
            sep="\t",
            file=outfile
        )

        part_number += 1
        pos = gap_end

    # Final component after the last gap
    if pos < len(sequence):

        component_length = len(sequence) - pos
        component_id = f"{name}_part{component_number:05d}"

        print(
            name,
            pos + 1,
            len(sequence),
            part_number,
            "W",
            component_id,
            1,
            component_length,
            "+",
            sep="\t",
            file=outfile
        )


def main():

    parser = argparse.ArgumentParser(
        description="Generate AGP records from FASTA, detecting N gaps."
    )

    parser.add_argument("fasta", help="Input FASTA file")
    parser.add_argument("agp", help="Output AGP file")

    parser.add_argument(
        "--min-gap",
        type=int,
        default=10,
        help="Minimum consecutive Ns to define a gap (default: 10)"
    )

    args = parser.parse_args()

    if args.min_gap < 1:
        parser.error("--min-gap must be at least 1")

    with open(args.agp, "w") as outfile:

        outfile.write("##agp-version 2.1\n")

        for name, sequence in read_fasta(args.fasta):
            write_agp(
                name,
                sequence,
                outfile,
                args.min_gap
            )


if __name__ == "__main__":
    main()
