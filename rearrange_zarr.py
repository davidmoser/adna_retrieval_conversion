import numpy as np
import yaml

import zarr
from convert_to_zarr_zip import convert_to_zarr_zip

# Memory for the individuals that are rearranged together
BUFFER_BYTES = 6 * 1024 ** 3

"""
In the original files vcf/eigenstrat, one row is one SNP
for learning it"s optimal to rearrange so that one row is one sample
in the resulting zarr array:
- Dim 0 is the sample dimension
- Dim 1 is the SNP dimension
- Dim 0 is chunked with "chunk_size"
- Dim 1 is not chunked
That means array[i] will retrieve all the SNPs for sample i which reside in a single file
It also means that retrieving all sample values for one SNP is array[:,j] and will retrieve
all the files. So, filtering or normalization of SNPs should happen before rearranging

Currently only copies the calldata array, other data is not copied.
"""


def rearrange_zarr(original_store, rearranged_store, array_path, ind_chunk):
    # Open the original zarr array
    original_array = zarr.open(original_store, mode="r")[array_path]

    # Get the shape of the original array
    shape = original_array.shape

    chunk_shape = original_array.chunks
    if chunk_shape[1] != shape[1]:
        raise ValueError("Iteration below only works if no chunking along dim 1")

    # writing directly to a zip store gives lots of warnings (overwriting files), not sure if it's an issue.
    store_path = rearranged_store.removesuffix(".zip")
    store = zarr.DirectoryStore(store_path)
    # Create a new zarr array with switched dimensions
    rearranged_array = zarr.zeros((shape[1], shape[0]), chunks=(ind_chunk, shape[0]), store=store, path=array_path,
                                  overwrite=True, dtype="int8",
                                  compressor=zarr.Blosc(cname="zstd", clevel=5, shuffle=0))

    # Collect all SNPs for as many individuals as fit into the buffer, then write them. That way each individual
    # chunk is written only once, at the cost of reading the original array once per group of individuals.
    group_size = max(1, BUFFER_BYTES // (shape[0] * ind_chunk)) * ind_chunk
    snp_step = 20 * chunk_shape[0]
    for ind_start in range(0, shape[1], group_size):
        ind_end = min(ind_start + group_size, shape[1])
        print(f"Rearranging individuals {ind_start} to {ind_end} of {shape[1]}")
        buffer = np.empty((ind_end - ind_start, shape[0]), dtype="int8")
        for snp_start in range(0, shape[0], snp_step):
            snp_end = min(snp_start + snp_step, shape[0])
            buffer[:, snp_start:snp_end] = original_array[snp_start:snp_end, ind_start:ind_end].T
        rearranged_array[ind_start:ind_end] = buffer

    # Finally to zip
    if rearranged_store.endswith(".zip"):
        convert_to_zarr_zip(store_path, remove_directory=True)


def rearrange_zarr_yaml(file_path):
    # Load config and call the main function with appropriate parameters.
    with open(file_path, "r") as f:
        config = yaml.safe_load(f)

    # Extract required and optional parameters
    original_store = config.get("original_store")
    rearranged_store = config.get("rearranged_store")
    array_path = config.get("array_path")
    ind_chunk = config.get("ind_chunk")

    rearrange_zarr(original_store, rearranged_store, array_path, ind_chunk)


if __name__ == "__main__":
    rearrange_zarr_yaml("config/rearrange_zarr.yaml")
