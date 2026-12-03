"""Cell x isoform UMI counts from equivalence classes that contain a single isoform.

Usage: unique_ec_counts.py TCC.mtx TCC.ec.txt TCC.barcodes.txt TRANSCRIPTS.txt OUT_DIR

Reads in an equivalence class compatible with several isoforms are ambiguous and are not
counted; each isoform's count is the UMIs of the equivalence class containing only it.
Writes OUT_DIR/matrix.mtx (cells x isoforms), barcodes.txt and transcripts.txt.
"""
import os
import shutil
import sys
from collections import defaultdict


def main(tcc_mtx, ec_txt, barcodes, transcripts, out_dir):
    # Column j of the TCC matrix is line j of the ec file: "<ec id>\t<transcript indices>"
    single = {}
    with open(ec_txt) as f:
        for column, line in enumerate(f, start=1):
            members = line.rstrip("\n").split("\t")[1].split(",")
            if len(members) == 1:
                single[column] = int(members[0]) + 1

    with open(transcripts) as f:
        n_transcripts = sum(1 for _ in f)

    counts = defaultdict(float)
    total = 0.0
    with open(tcc_mtx) as f:
        for line in f:
            if not line.startswith("%"):
                n_cells = int(line.split()[0])
                break
        for line in f:
            row, column, value = line.split()
            value = float(value)
            total += value
            if int(column) in single:
                counts[(int(row), single[int(column)])] += value

    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, "matrix.mtx"), "w") as out:
        out.write("%%MatrixMarket matrix coordinate real general\n")
        out.write(f"{n_cells} {n_transcripts} {len(counts)}\n")
        for (row, column), value in sorted(counts.items()):
            out.write(f"{row} {column} {value:g}\n")
    shutil.copy(barcodes, os.path.join(out_dir, "barcodes.txt"))
    shutil.copy(transcripts, os.path.join(out_dir, "transcripts.txt"))

    kept = sum(counts.values())
    print(f"{len(single):,} single-isoform equivalence classes; {kept / total:.1%} of UMIs "
          f"counted, the rest are compatible with several isoforms", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:6])
