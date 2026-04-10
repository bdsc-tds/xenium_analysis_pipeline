import sys
import argparse
from pathlib import Path
import pandas as pd
from bats.pp import load_zarr


def parse_args():
    sys_args_parser = argparse.ArgumentParser(
        description="Extract expected count matrix from BASIS."
    )

    sys_args_parser.add_argument(
        "--input",
        required=True,
        type=str,
        help="path to the input data",
    )

    sys_args_parser.add_argument(
        "--output",
        required=True,
        type=str,
        help="path to the output file",
    )

    sys_args_parser.add_argument(
        "-l",
        type=str,
        default=None,
        help="path to the log file",
    )

    ret = sys_args_parser.parse_args()
    
    assert Path(ret.input).exists()

    Path(ret.output).parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    return ret


if __name__ == "__main__":
    args = parse_args()

    if args.l is not None:
        old_stdout = sys.stdout
        old_stderr = sys.stderr

        _log = open(args.l, "w", encoding="utf-8")

        sys.stdout = _log
        sys.stderr = _log
    
    basis = load_zarr(args.input)
    
    cnts = pd.DataFrame(
        data=basis["probabilistic_adata"].X.toarray(),
        columns=basis["probabilistic_adata"].var_names,
    )
    cnts["cell_id"] = basis["probabilistic_adata"].obs_names
    
    cnts.to_parquet(
        args.output,
    )

    if args.l is not None:
        _log.close()
        sys.stdout = old_stdout
        sys.stderr = old_stderr
