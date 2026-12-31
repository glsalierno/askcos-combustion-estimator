"""Read a prediction CSV and write its Gibbs free energy of formation lookup."""

import argparse
import logging
from ast import literal_eval
from pathlib import Path

import pandas as pd
from rdkit import Chem
from thermo import Chemical

logger = logging.getLogger(__name__)

DEFAULT_INPUT_CSV = "output_reactivity_oxygen_20250505_150317.csv"
DEFAULT_OUTPUT_CSV = "delta_gf_values.csv"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--log-level",
        choices=("DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"),
        type=str.upper,
        default="INFO",
    )
    parser.add_argument("--log-file", type=Path, help="Also append logs to this file.")
    parser.add_argument(
        "input_csv",
        nargs="?",
        type=Path,
        default=None,
        help=(
            "Prediction output CSV to read (columns original_smiles and product_smiles). "
            f"Default: {DEFAULT_INPUT_CSV}"
        ),
    )
    parser.add_argument(
        "-i",
        "--input",
        dest="input_option",
        type=Path,
        default=None,
        help="Same as the positional input_csv.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=Path(DEFAULT_OUTPUT_CSV),
        help=f"CSV to write (default: {DEFAULT_OUTPUT_CSV}).",
    )
    args = parser.parse_args()
    handlers: list[logging.Handler] = [logging.StreamHandler()]
    if args.log_file:
        try:
            handlers.append(logging.FileHandler(args.log_file, encoding="utf-8"))
        except OSError as error:
            parser.error(f"Could not open --log-file: {error}")
    logging.basicConfig(
        level=args.log_level,
        format="%(asctime)s %(levelname)s %(name)s %(message)s",
        handlers=handlers,
    )

    if args.input_csv is not None and args.input_option is not None:
        parser.error(
            "Give the input CSV either as a positional argument or with --input, not both."
        )
    input_csv = args.input_option or args.input_csv or Path(DEFAULT_INPUT_CSV)
    if not input_csv.is_file():
        parser.error(
            f"Input CSV not found: {input_csv.name}. Pass the prediction output CSV as an argument."
        )

    # Read the CSV file
    data = pd.read_csv(input_csv)

    # Collect all unique SMILES (input and products)
    unique_smiles = set()

    # Add input SMILES
    for smiles in data["original_smiles"]:
        if pd.notna(smiles):
            unique_smiles.add(smiles)

    # Add product SMILES (parse the JSON-like string)
    for product_str in data["product_smiles"]:
        if pd.isna(product_str) or product_str == "":
            continue
        # Replace single quotes with double quotes for JSON parsing
        product_str = product_str.replace("'", '"')
        try:
            products = literal_eval(product_str)
            for product in products:
                product_smiles = product.get("outcome", "")
                if product_smiles:
                    unique_smiles.add(product_smiles)
        except (
            ValueError,
            SyntaxError,
            TypeError,
            AttributeError,
            MemoryError,
            RecursionError,
        ) as e:
            logger.warning("Could not parse product SMILES (%s)", type(e).__name__)
            continue

    # Calculate Delta Gf for each unique SMILES
    delta_gf_data = []
    for smiles in unique_smiles:
        try:
            # Validate SMILES
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                logger.warning("Invalid SMILES: %r", smiles)
                continue
            # Calculate Delta Gf using thermo
            chem = Chemical(smiles)
            delta_gf = chem.Gf  # Gibbs free energy of formation in J/mol
            if delta_gf is not None:
                delta_gf_kcal_mol = delta_gf / 4184  # Convert J/mol to kcal/mol
                delta_gf_data.append({"smiles": smiles, "delta_gf": delta_gf_kcal_mol})
            else:
                logger.warning("Delta Gf unavailable for SMILES %r", smiles)
        except (
            ValueError,
            TypeError,
            KeyError,
            ArithmeticError,
        ) as e:  # thermo: unknown id -> ValueError
            logger.warning(
                "Delta Gf lookup failed for SMILES %r (%s)", smiles, type(e).__name__
            )

    # Save to CSV
    delta_gf_df = pd.DataFrame(delta_gf_data)
    delta_gf_df.to_csv(args.output, index=False)
    logger.info("Saved Delta Gf values to %s", args.output.name)


if __name__ == "__main__":
    main()
