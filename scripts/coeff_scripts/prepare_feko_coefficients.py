# Copyright (C) 2025 ASTRON (Netherlands Institute for Radio Astronomy)
# SPDX-License-Identifier: GPL-3.0-or-later

import logging
import sys
from argparse import ArgumentParser
from pathlib import Path

import h5py
import numpy as np

logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
)


def parse_args(args):
    parser = ArgumentParser(
        description="Prepare FEKO coefficients for further processing."
    )
    parser.add_argument(
        "input_files",
        type=Path,
        nargs="+",
        help="Path to the input HDF5 file containing FEKO coefficients.",
    )
    parser.add_argument(
        "output_directory",
        type=Path,
        help="Path to the output directory to save processed coefficients.",
    )
    parser.add_argument(
        "--max-order",
        type=int,
        default=0,
        help="Maximum spherical harmonic order. If zero uses the max available order from the input files.",
    )
    return parser.parse_args(args)


def dset_key_to_antenna(dset_key: str) -> str:
    return dset_key.split("_")[0][1:]


def process_feko_dataset(dataset_x, dataset_y, n_elements):
    n_elements_x = min(n_elements, dataset_x.shape[1])
    n_elements_y = min(n_elements, dataset_y.shape[1])

    # TE and TM indicate Transverse Electric and Transverse Magnetic.
    te_tm_x = np.zeros(
        int(
            n_elements,
        ),
        dtype=np.complex128,
    )
    te_tm_y = np.zeros(
        int(
            n_elements,
        ),
        dtype=np.complex128,
    )

    te_tm_x[:n_elements_x] = dataset_x[0, :n_elements] * np.exp(
        1j * np.deg2rad(dataset_x[1, :n_elements])
    )
    te_tm_y[:n_elements_y] = dataset_y[0, :n_elements] * np.exp(
        1j * np.deg2rad(dataset_y[1, :n_elements])
    )

    te_x = te_tm_x[0::2]
    te_y = te_tm_y[0::2]
    tm_x = te_tm_x[1::2]
    tm_y = te_tm_y[1::2]
    coeffs = np.asarray([te_x, tm_x, te_y, tm_y], dtype=np.complex128)
    coeffs = np.ascontiguousarray(coeffs.T, dtype=np.complex128)

    return coeffs


def process_feko_file(
    input_file: Path, output_directory: Path, max_order: int = 0
):
    output_file = output_directory / input_file.name

    # The input is an HDF5 file with Transverse Electric and Transverse
    # Magnetic values for each antenna + frequency combination.
    with h5py.File(input_file, "r") as f:
        antennas = np.array(
            sorted(
                {
                    int(dset_key_to_antenna(dset))
                    for dset in f.keys()
                    if dset != "modes"
                }
            )
        )
        first_key, *_ = f.keys()
        frequency = first_key.split("_")[-1]
        n_antennas = len(antennas)
        components = np.array(["TE_X", "TM_X", "TE_Y", "TM_Y"], dtype="S6")
        l_max = f["modes"][2, -1]
        if max_order > 0:
            if max_order > l_max:
                logging.error(
                    f"Specified max order {max_order} is greater than available max order {l_max}. Using {l_max}."
                )
                raise SystemExit(1)
            l_max = max_order

        n_coefficients = 2 * l_max * (l_max + 2)
        logging.info(
            f"Processing file {input_file.name} with {n_antennas} antennas at frequency {frequency}"
        )
        with h5py.File(output_file, "w") as out_f:
            out_f.attrs["frequency_in_Hz"] = int(frequency)
            out_f["antennas"] = antennas
            out_f["components"] = components
            out_f["antennas"].make_scale()
            out_f["components"].make_scale()

            coefficients = out_f.create_dataset(
                "coefficients",
                shape=(n_antennas, n_coefficients // 2, 4),
                dtype=np.complex128,
            )
            # Copy modes dataset without changes
            for i, antenna in enumerate(antennas):
                l_max = f["modes"][2, -1]
                dataset_x = f[f"X{antenna}_{frequency}"]
                dataset_y = f[f"Y{antenna}_{frequency}"]
                logging.debug(
                    f"Processing antenna {antenna} with datasets X{antenna}_{frequency} and Y{antenna}_{frequency}"
                )
                processed_data = process_feko_dataset(
                    dataset_x, dataset_y, n_coefficients
                )
                processed_data[np.isnan(processed_data)] = 0.0
                coefficients[i, :, :] = processed_data
            coefficients.dims[0].attach_scale(out_f["antennas"])
            coefficients.dims[2].attach_scale(out_f["components"])
            out_f.create_dataset(
                "modes", data=f["modes"][:, :n_coefficients:2], dtype=np.int32
            )


def main(args):
    args = parse_args(args)

    input_files = args.input_files
    output_directory = args.output_directory
    for input_file in input_files:
        process_feko_file(input_file, output_directory, args.max_order)

    print(f"Processed FEKO coefficients saved to {output_directory}")


if __name__ == "__main__":
    main(sys.argv[1:])
