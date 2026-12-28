#!/usr/bin/env python3
"""Time ``variantscope analyze`` on a random VCF. Usage: measure_throughput.py SITES SAMPLES"""

from __future__ import annotations

import random
import sys
import tempfile
import time
from pathlib import Path

from variantscope.cli import app

HEADER = """##fileformat=VCFv4.2
##reference=random
##contig=<ID=1,length=999999999>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Quality">
"""


def main(n_sites: int, n_samples: int) -> None:
    rng = random.Random(1)
    with tempfile.TemporaryDirectory() as folder:
        source = Path(folder) / "random.vcf"
        with source.open("w") as handle:
            columns = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO", "FORMAT"] + [
                f"s{i}" for i in range(n_samples)
            ]
            handle.write(HEADER + "\t".join(columns) + "\n")
            for site in range(n_sites):
                ref, alt = rng.sample("ACGT", 2)
                p = rng.random() ** 2
                calls = [
                    f"{int(rng.random() < p)}/{int(rng.random() < p)}:{rng.randint(5, 30)},{rng.randint(5, 30)}"
                    f":{rng.randint(20, 60)}:{rng.randint(20, 99)}"
                    for _ in range(n_samples)
                ]
                fields = ["1", str(100 + 50 * site), ".", ref, alt, "50", "PASS", ".", "GT:AD:DP:GQ", *calls]
                handle.write("\t".join(fields) + "\n")
        start = time.perf_counter()
        app(["analyze", "-i", str(source), "-o", str(Path(folder) / "out")], standalone_mode=False)
        print(f"{n_sites:,} sites x {n_samples} samples: {time.perf_counter() - start:.1f} s")


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]))
