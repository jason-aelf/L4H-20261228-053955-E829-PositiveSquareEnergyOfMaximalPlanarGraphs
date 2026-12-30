# SPDX-License-Identifier: Apache-2.0
"""Enumerate unlabelled triangulations through plantri and check Gram certificates.

Floating-point eigendecompositions propose witnesses. Integer arithmetic
alone accepts a witness. For K = WWᵀ / scale² the certificate is
2 tr(A WWᵀ) scale² - tr((WWᵀ)²) > 3 n scale⁴.
"""
import argparse
import itertools
import subprocess
import time

import numpy as np


def check_batch(records, order):
    payload = np.frombuffer(b"".join(row[1:] for row in records), dtype=np.uint8)
    bits = np.unpackbits((payload - 63).reshape(len(records), -1), axis=1)
    columns = (np.arange(bits.shape[1] // 8)[:, None] * 8 + np.arange(2, 8)).ravel()
    left, right = np.tril_indices(order, -1)
    adjacency = np.zeros((len(records), order, order), dtype=np.int64)
    adjacency[:, left, right] = bits[:, columns[:len(left)]]
    adjacency[:, right, left] = adjacency[:, left, right]
    if (adjacency.sum(axis=(1, 2)) != 6 * order - 12).any():
        raise ValueError("invalid triangulation edge count")
    eigenvalues, vectors = np.linalg.eigh(adjacency)
    scale = 256
    weights = np.rint(scale * vectors * np.sqrt(eigenvalues.clip(min=0))[:, None, :])
    max_weight = int(np.abs(weights).max())
    gram_bound = order * max_weight**2
    if order**2 * (gram_bound**2 + 2 * gram_bound * scale**2) + 3 * order * scale**4 >= 2**63:
        raise OverflowError("certificate evaluation could overflow int64")
    weights = weights.astype(np.int64)
    gram = weights @ weights.transpose(0, 2, 1)
    numerator = (
        2 * scale**2 * (adjacency * gram).sum(axis=(1, 2))
        - (gram * gram).sum(axis=(1, 2))
    )
    margin = numerator - 3 * order * scale**4
    index = int(margin.argmin())
    high_degree = (adjacency.sum(axis=1).max(axis=1) >= 14)
    return int(margin[index]), records[index], int(high_degree.sum())


def verify(executable, order):
    start = time.monotonic()
    count = high_degree_count = 0
    smallest = None
    try:
        with subprocess.Popen([executable, "-g", str(order)], stdout=subprocess.PIPE) as process:
            records = (line.rstrip(b"\r\n") for line in process.stdout)
            records = (line for line in records if line != b">>graph6<<")
            while batch := list(itertools.islice(records, 2048)):
                if any(len(line) != 1 + (order * (order - 1) // 2 + 5) // 6
                       or line[0] != 63 + order or any(not 63 <= item <= 126 for item in line)
                       for line in batch):
                    raise ValueError("malformed graph6 record")
                margin, witness, high_degree = check_batch(batch, order)
                count += len(batch)
                high_degree_count += high_degree
                if smallest is None or margin < smallest[0]:
                    smallest = margin, witness
                if margin <= 0:
                    raise ValueError(f"uncertified graph {witness!r}, margin numerator {margin}")
            if process.wait() or not count:
                raise RuntimeError("plantri returned no graphs or failed")
        print(f"n={order} graphs={count} max_degree_at_least_14={high_degree_count} "
              f"minimum_certificate_margin={smallest[0]}/4294967296 "
              f"graph6={smallest[1].decode()!r} status=verified", flush=True)
    finally:
        print(f"n={order} processed={count} elapsed={time.monotonic()-start:.3f}s", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plantri")
    parser.add_argument("orders", type=int, nargs="+")
    options = parser.parse_args()
    for n in options.orders:
        if not 4 <= n <= 62:
            parser.error("only single-byte graph6 vertex counts are supported")
        verify(options.plantri, n)
