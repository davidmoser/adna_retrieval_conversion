from multiprocessing import Pool

import numpy as np
import zarr

from common import load_config

"""
Checks that the conversion is exact: compares all genotypes, SNPs and samples in the Zarr files with the downloaded
ancestrymap files. The .geno file is decoded here directly, independent of convertf and the conversion scripts.
"""

HEADER_BYTES = 48
# Two bits per genotype, counting the reference alleles, with 3 for missing. Zarr counts the alternative alleles.
CODES = np.array([2, 1, 0, 3], dtype="int8")
DECODED_BYTES = np.array([[CODES[(byte >> shift) & 3] for shift in (6, 4, 2, 0)] for byte in range(256)], dtype="int8")


def open_geno(path):
    with open(path, "rb") as f:
        header = f.read(HEADER_BYTES).split()
    if header[0] != b"TGENO":
        raise ValueError(f"Expected a transpose packed file (TGENO), got {header[0]}")
    individuals, snps = int(header[1]), int(header[2])
    row_bytes = max(HEADER_BYTES, (snps + 3) // 4)
    return np.memmap(path, dtype="uint8", mode="r", offset=HEADER_BYTES, shape=(individuals, row_bytes)), snps


def init_worker(config):
    global geno, by_ind, by_snp
    geno, _ = open_geno(config["geno_file"])
    by_ind = zarr.open(config["ind_chunked"], mode="r")["calldata/GT"]
    by_snp = zarr.open(config["snp_chunked"], mode="r")["calldata/GT"]


def count_ind_mismatches(block):
    start, end = block
    expected = DECODED_BYTES[geno[start:end]].reshape(end - start, -1)[:, :by_ind.shape[1]]
    return int((by_ind[start:end] != expected).sum())


def count_snp_mismatches(block):
    # start is a multiple of 4, so it's at the beginning of a byte
    start, end = block
    individuals = by_snp.shape[1]
    packed = geno[:individuals, start // 4:(end + 3) // 4]
    expected = DECODED_BYTES[packed].reshape(individuals, -1)[:, :end - start]
    return int((by_snp[start:end] != expected.T).sum())


def blocks(total, size):
    return [(i, min(i + size, total)) for i in range(0, total, size)]


def main():
    config = load_config()
    geno_shape, snps = open_geno(config["geno_file"])
    individuals = min(config.get("ind_max") or geno_shape.shape[0], geno_shape.shape[0])
    snps = min(config.get("snp_max") or snps, snps)
    ind_chunked = zarr.open(config["ind_chunked"], mode="r")
    snp_chunked = zarr.open(config["snp_chunked"], mode="r")
    failed = []

    def check(name, ok):
        print(f"{'OK    ' if ok else 'FAILED'} {name}", flush=True)
        if not ok:
            failed.append(name)

    for name, array, shape in (("individual-chunked", ind_chunked["calldata/GT"], (individuals, snps)),
                               ("SNP-chunked", snp_chunked["calldata/GT"], (snps, individuals))):
        check(f"{name}: shape {array.shape}, {array.dtype}", array.shape == shape and array.dtype == "int8")
    if failed:
        raise SystemExit("Shapes or types are wrong, not comparing the values")

    with open(config["ind_file"]) as f:
        samples = [line.split()[0] for line in f][:individuals]
    check("sample IDs", snp_chunked["samples"][:].tolist() == samples)
    with open(config["snp_file"]) as f:
        rows = [line.split() for line in f][:snps]
    variants = snp_chunked["variants"]
    check("SNP IDs", variants["ID"][:].tolist() == [r[0] for r in rows])
    check("SNP positions", variants["POS"][:].tolist() == [int(r[3]) for r in rows])
    check("reference alleles", variants["REF"][:].tolist() == [r[4] for r in rows])
    check("alternative alleles", variants["ALT"][:, 0].tolist() == [r[5] for r in rows])

    with Pool(5, initializer=init_worker, initargs=(config,)) as pool:
        for name, function, work in (
                ("individual-chunked", count_ind_mismatches, blocks(individuals, 100)),
                ("SNP-chunked", count_snp_mismatches, blocks(snps, 8192))):
            mismatches = sum(pool.imap_unordered(function, work))
            check(f"{name}: {mismatches} of {individuals * snps} genotypes differ", mismatches == 0)

    if failed:
        raise SystemExit(f"{len(failed)} check(s) failed")


if __name__ == "__main__":
    main()
