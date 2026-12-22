#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""cli: a TamiPami command line interfaces application module"""
import argparse
import logging
import tempfile
import os
import sys
import multiprocessing
from pathlib import Path
from typing import Optional

import pandas as pd
import matplotlib.pyplot as plt

from tamipami import pam
from tamipami import degenerate
from tamipami import fastq
from tamipami import tpio
from tamipami.cli_utils import cutoff_arg_validator, fraction_arg_validator
from tamipami.config import config
from tamipami._version import __version__

logger = logging.getLogger(__name__)


def _fraction_below_one(value: str) -> float:
    x = float(value)
    if not 0 <= x < 1:
        raise argparse.ArgumentTypeError("must be at least 0 and less than 1")
    return x


def _nonnegative_float(value: str) -> float:
    x = float(value)
    if x < 0:
        raise argparse.ArgumentTypeError("must be 0 or more")
    return x


def logger_setup(logfile: str, filemode: str = "w") -> None:
    logdir = os.path.dirname(logfile)
    if logdir and not os.path.exists(logdir):
        os.makedirs(logdir, exist_ok=True)
        
    log_level = os.getenv("LOG_LEVEL", "INFO")
    numeric_level = getattr(logging, log_level.upper(), logging.INFO)
    
    # Get the root logger directly
    root_logger = logging.getLogger("")
    root_logger.setLevel(numeric_level)
    
    # CRITICAL: Clear any existing handlers added by Streamlit
    if root_logger.hasHandlers():
        root_logger.handlers.clear()

    # 1. File Handler Setup
    log_format = os.getenv(
        "LOG_FORMAT", "%(asctime)s %(name)-12s %(levelname)-8s %(message)s"
    )
    date_format = os.getenv("DATE_FORMAT", "%m-%d %H:%M")
    
    file_handler = logging.FileHandler(logfile, mode=filemode)
    file_handler.setFormatter(logging.Formatter(log_format, datefmt=date_format))
    root_logger.addHandler(file_handler)

    # 2. Console Handler Setup
    console = logging.StreamHandler(sys.stderr) 
    console.setLevel(logging.INFO)
    
    console_formatter = logging.Formatter("%(asctime)s: %(levelname)-8s %(message)s")
    console.setFormatter(console_formatter)
    
    root_logger.addHandler(console)



def myparser() -> argparse.ArgumentParser:
    """
    Creates and configures an ArgumentParser for the TamiPami CLI application.

    This function sets up the argument parser with subcommands and options
    for processing and predicting PAM/TAM sequences from high throughput
    sequencing data. It includes options for specifying input files, output
    locations, and various parameters related to the sequencing data and
    analysis.

    Returns:
        argparse.ArgumentParser: A configured ArgumentParser object with
        subcommands and arguments for the TamiPami CLI.
    """
    parser = argparse.ArgumentParser(
        description="TamiPami: a CLI application to parse high throughput PAM/TAM site sequencing data"
    )
    parser.add_argument("--log", help="Log file", default="tamipami.log")
    sub_parsers = parser.add_subparsers(dest="subcommand")

    parser.add_argument("-V", "--version", action="version", version=__version__)

    # --- Add Streamlit serve subcommand ---
    parser_serve = sub_parsers.add_parser(
        "serve", help='Subcommand "serve": launch the Tamipami web application.'
    )
    parser_serve.add_argument(
        "--port",
        type=int,
        default=8501,
        help="Port to run the server on (default: 8501)",
    )
    parser_serve.add_argument(
        "--host",
        type=str,
        default="localhost",
        help="Host address for the server (default: localhost)",
    )

    parser_process = sub_parsers.add_parser(
        "process",
        help='Sub-command "process": used to process FASTQ data into a summarized json output',
    )
    parser_process.add_argument(
        "--cont1",
        "-c",
        type=str,
        required=True,
        help="A forward .fastq, .fq, .fastq.gz or .fq.gz file. .",
    )
    parser_process.add_argument(
        "--cont2",
        "-c2",
        type=str,
        required=False,
        help="Optional reverse .fastq, .fq, .fastq.gz or .fq.gz file for paired-end runs. Provide both --cont2 and --exp2, or omit both for single-end.",
    )
    parser_process.add_argument(
        "--exp1",
        "-e",
        type=str,
        required=True,
        help="A forward .fastq, .fq, .fastq.gz or .fq.gz file.",
    )
    parser_process.add_argument(
        "--exp2",
        "-e2",
        type=str,
        required=False,
        help="Optional reverse .fastq, .fq, .fastq.gz or .fq.gz file for paired-end runs. Provide both --cont2 and --exp2, or omit both for single-end.",
    ),
    parser_process.add_argument(
        "--outfile",
        type=str,
        help="A path to a hdf5 file of the results, if missing binary data will be sent to STDOUT.",
    ),
    parser_process.add_argument(
        "--library",
        type=str,
        choices=["RTW554", "RTW555", "RTW572", "RTW574"],
        required=False,
        help="The Addgene library pool. For custom pools use the --spacer and --orientation flags",
    )
    parser_process.add_argument(
        "--spacer",
        type=str,
        required=False,
        help="The spacer sequence for the guide RNA. Not needed if ---library is used",
    )
    parser_process.add_argument(
        "--orientation",
        type=str,
        choices=["3prime", "5prime"],
        required=False,
        help="the side of the spacer the PAM/TAM is on",
    )
    parser_process.add_argument(
        "--length",
        choices=range(3, 6),
        metavar="[3-5]",
        default=5,
        type=int,
        help=" The length of the PAM or TAM sequences",
    )

    # create a subparser for the predict command to provide the degenerate sequences and output data  given a cutoff and length
    parser_predict = sub_parsers.add_parser(
        "predict",
        help='Subcommand "predict" use to predict PAMs/TAMs and summary data for a selected length and cutoff value',
    )
    parser_predict.add_argument(
        "--input",
        type=str,
        required=False,
        help="An file containing the data from a TamiPami process run or downloaded data from the web app, if no input is provided STDIN will be assumed",
    )
    parser_predict.add_argument(
        "--cutoff",
        type=cutoff_arg_validator,
        required=False,
        help=(
            "Z-score cutoffs as a JSON dictionary with integer keys [3-5] and numeric values. "
            'Example: \'{"3": 0.7, "4": 0.85, "5": 0.93}\'. '
            "Keys must be integers between 3 and 5. Values must be numbers. "
            "If given, it replaces --selection. If omitted, the --selection rule is used."
        ),
    )
    parser_predict.add_argument(
        "--selection",
        choices=["bh", "auto"],
        default="bh",
        help=(
            "How k-mers are selected when --cutoff is not given. 'bh' selects the k-mers that are "
            "depleted by more than --min_depletion at a Benjamini-Hochberg adjusted p-value <= 0.05, "
            "testing only k-mers with at least --min_expected expected experimental reads, and "
            "selects none when no k-mer qualifies. 'auto' selects the k-mers above a z-score "
            "cutoff found by clustering the scores, which always selects some k-mers. "
            "(default: %(default)s)"
        ),
    )
    parser_predict.add_argument(
        "--min_depletion",
        type=_fraction_below_one,
        default=pam.MIN_DEPLETION,
        help=(
            "Minimum depletion (0 <= value < 1) for the 'bh' selection: a k-mer is called only if it "
            "is depleted by more than this fraction relative to the uncut k-mers. 0 tests for any "
            "depletion. Assays that deplete strong sites only partly (short incubations) may need a "
            "smaller value. (default: %(default)s)"
        ),
    )
    parser_predict.add_argument(
        "--min_expected",
        type=_nonnegative_float,
        default=pam.MIN_EXPECTED,
        help=(
            "Detection limit for the 'bh' selection: only k-mers whose expected experimental read "
            "count with no depletion is at least this are tested. Below it a depletion cannot be "
            "told from counting noise. (default: %(default)s)"
        ),
    )
    parser_predict.add_argument(
        "--max_fraction",
        type=fraction_arg_validator,
        default=pam.MAX_SELECTED_FRACTION,
        help=(
            "The largest fraction of k-mers, ranked by z-score, that can be selected as PAM/TAM "
            "sites. A cutoff that would select more is raised to this limit. Use 1 to disable. "
            "(default: %(default)s)"
        ),
    )
    parser_predict.add_argument(
        "--predict_out",
        type=str,
        required=True,
        help="A file directory containing the PAM/TAM and degenerate sequences identified",
    )

    return parser


spacer_dict = config["spacer_dict"]


def parse_lib(args: argparse.Namespace) -> tuple[str, str]:
    """
    Parse library-specific configuration for spacer and orientation.

    Args:
        args (argparse.Namespace): The command-line arguments containing library,
        spacer, and orientation information.

    Returns:
        tuple[str, str]: A tuple containing the spacer and orientation values.
        If a library is specified, these values are retrieved from the configuration;
        otherwise, they default to the provided arguments.
    """
    if args.library:
        spacer = config["spacer_dict"].get(args.library, {}).get("spacer", args.spacer)
        orientation = (
            config["spacer_dict"]
            .get(args.library, {})
            .get("orientation", args.orientation)
        )
    else:
        spacer = args.spacer
        orientation = args.orientation
    return spacer, orientation


def process_fastq_wrapper(args_tuple):
    """
    Wrapper function to process FASTQ files using provided arguments with multiprocessing.

    Args:
        args_tuple (tuple): Contains (fastq1, fastq2, spacer, orientation, pamlen).

    Returns:
        tuple: Result from fastq.process, including kmer counts, total reads, and guide detections.
    """
    fastq1, fastq2, spacer, orientation, pamlen = args_tuple
    return fastq.process(
        fastq=fastq1,
        fastq2=fastq2,
        pamlen=pamlen,
        spacer=spacer,
        orientation=orientation,
    )


def process(args: argparse.Namespace = None) -> tuple[pam.pamSeqExp, dict]:
    """
    Process control and experimental FASTQ files to generate a pamSeqExp object and run summary.

    Args:
        args (argparse.Namespace, optional): Command-line arguments specifying input files, spacer, orientation, and kmer length.

    Returns:
        tuple[pam.pamSeqExp, dict]: A tuple containing the pamSeqExp object and a run summary dictionary.

    Raises:
        FileNotFoundError: If an input file is not found.
        ValueError: If input arguments are invalid.
        Exception: For unexpected errors during processing.
    """
    try:
        with tempfile.TemporaryDirectory() as datadir:
            os.chmod(datadir, 0o700)
            spacer, orientation = parse_lib(args)
            logging.info(f"spacer: {spacer}")
            logging.info(f"orientation: {orientation}")
            run_summ = {"cont": {}, "exp": {}}

            # Validate paired-end vs single-end inputs
            if bool(args.cont2) != bool(args.exp2):
                raise ValueError(
                    "Invalid input: provide both --cont2 and --exp2 for paired-end processing, or omit both for single-end."
                )
            paired_end = bool(args.cont2) and bool(args.exp2)
            if paired_end:
                logging.info("Paired-end mode enabled.")
            else:
                logging.info("Single-end mode enabled.")

            # Prepare arguments for both calls
            tasks = [
                (args.cont1, args.cont2, spacer, orientation, args.length),
                (args.exp1, args.exp2, spacer, orientation, args.length),
            ]

            with multiprocessing.Pool(processes=2) as pool:
                results = pool.map(process_fastq_wrapper, tasks)

            (cont_raw, run_summ["cont"]["tot"], run_summ["cont"]["targets"]) = results[
                0
            ]
            (exp_raw, run_summ["exp"]["tot"], run_summ["exp"]["targets"]) = results[1]

            pamexpobj = pam.pamSeqExp(ctl=cont_raw, exp=exp_raw, position=orientation)
            pamexpobj.ensure_multikmerdict(mink=3)  # build once, explicitly
            return pamexpobj, run_summ
    except FileNotFoundError as e:
        logging.error(f"File not found: {e}")
        raise
    except ValueError as e:
        logging.error(f"Value error: {e}")
        raise
    except Exception as e:
        logging.error("Unexpected error processing the fastq files")
        raise


def _create_directories(outdir: str, subdir_list: list) -> str:
    """Create a main output directory and specified subdirectories.

    Args:
        outdir (str): The path to the main output directory.
        subdir_list (list): A list of subdirectories to create within the main directory.

    Raises:
        FileExistsError: If the output directory already exists.
        OSError: If there is an error creating the directory.

    Logs a warning if the subdir_list is empty and logs errors for exceptions.
    """
    try:
        # Create the main directory
        Path(outdir).mkdir(parents=True, exist_ok=True)

        # Check if subdir_list is empty
        if not subdir_list:
            logging.warning(
                "The subdir_list is empty. No subdirectories will be created."
            )

        # Create the subdirectories
        for subdir in subdir_list:
            subdir_path = Path(outdir) / subdir
            subdir_path.mkdir(parents=True, exist_ok=True)

    except FileExistsError as fee:
        logging.error(
            f"The output directory already exists please remove it or specify a new location {fee}"
        )
        raise

    except OSError as e:
        logging.error(f"Error creating directory '{outdir}': {e}")
        raise

    return outdir


def _mk_outputs(
    pamseqobj: pam.pamSeqExp,
    outdir: str,
    lenval: int,
    cutoff: Optional[float],
    selected: Optional[list] = None,
    legend_title: Optional[str] = None,
):
    """
    Generates and saves outputs for a given PAM/TAM sequence experiment.

    This function processes kmer data from a pamSeqExp object, generating a sequence
    motif logo, histogram plot, and degenerate sequence file for a specified kmer length
    and selection. It saves these outputs to a specified directory.

    Args:
        pamseqobj (pam.pamSeqExp): The pamSeqExp object containing multikmer data.
        outdir (str): The directory path where outputs will be saved.
        lenval (int): The kmer length to process.
        cutoff (float | None): The z-score cutoff for filtering kmers. With `selected`, it is
            only the position of the line in the histogram (None draws no line).
        selected (list[str] | None): The selected k-mers. If None, the k-mers with a z-score at
            or above `cutoff` are selected. An empty list selects nothing: the logo is skipped
            and the degenerate file is empty.
        legend_title (str | None): The histogram legend title naming the selection rule.
            The histogram colors exactly the selected k-mers.

    Raises:
        ValueError: If `outdir` is not a valid directory, `lenval` is not a positive
        integer.
        KeyError: If the specified kmer length is not found in multikmerdict.
        FileNotFoundError: If a file cannot be saved in the specified directory.
        Exception: For any unexpected errors during processing.
    """
    if not isinstance(outdir, str) or not os.path.isdir(outdir):
        raise ValueError("`outdir` must be a valid directory path.")
    if not isinstance(lenval, int) or lenval <= 0:
        raise ValueError("`lenval` must be a positive integer.")
    try:
        df = pamseqobj.multikmerdict[lenval]
        os.makedirs(os.path.join(outdir, str(lenval)), exist_ok=True)
        if selected is not None:
            filtered_df = df[df["kmers"].isin(selected)]
        else:
            filtered_df = df[df["zscore"] >= cutoff]
        if filtered_df.empty:
            logging.warning(
                "Length %d: no k-mers are selected, so no logo or degenerate sequences are written.",
                lenval,
            )
        else:
            fig = pamseqobj.make_logo(
                length=lenval,
                cutoff=cutoff,
                score_type="zscore",
                above=False,
                filename=os.path.join(
                    outdir, str(lenval), "logo." + config["logo_file_type"]
                ),
                **({"kmers": filtered_df["kmers"].tolist()} if selected is not None else {}),
            )
            if fig is not None:
                plt.close(fig)
        df.to_csv(os.path.join(outdir, str(lenval), "data.csv"), index=False)
        maxbins = config.get("histogram_bins", 100)
        tpio.histogram_plot(
            df,
            maxbins=maxbins,
            cutoff=cutoff,
            filename=os.path.join(outdir, str(lenval), "histogram.html"),
            selected=df["kmers"].isin(filtered_df["kmers"]).to_numpy(),
            legend_title=legend_title or (f"z-score >= {cutoff:.2f}" if cutoff is not None else None),
        )
        if filtered_df.empty:
            dseqs, proven = [], True
        else:
            dseqs, proven = degenerate.solve_degenerates(filtered_df["kmers"].tolist())
        if not proven:
            logging.warning(
                "Length %d: the degenerate sequences are an exact cover of the selected k-mers "
                "but were not proven to be the smallest set (solver time limit reached).",
                lenval,
            )
        # proven_optimal is per selection: False means an exact cover not proven minimal
        degen_df = pd.DataFrame({"PAM/TAM site": dseqs, "proven_optimal": proven})
        degen_df.to_csv(
            os.path.join(outdir, str(lenval), "degenerate_pam_tam.csv"), index=False
        )
    except KeyError as e:
        logging.error(
            f"KeyError: Could not find kmer length {lenval} in multikmerdict."
        )
        raise e
    except FileNotFoundError as e:
        logging.error(f"FileNotFoundError: Could not save file in directory {outdir}.")
        raise e
    except Exception as e:
        logging.error(f"Unexpected error occurred for kmer length {lenval}: {str(e)}")
        raise e

def predict(args: argparse.Namespace = None) -> None:
    """
    Predicts TAM/PAM sites using input data from an HDF file or stream.

    This function imports multikmer data, selects the k-mers, and generates output
    directories and files for each kmer length. By default the selected k-mers are the
    k-mers depleted by more than --min_depletion at BH q <= 0.05 above the --min_expected
    detection limit; `--selection auto` uses a z-score
    cutoff from clustering the scores, and `--cutoff` gives z-score cutoffs explicitly.

    Args:
        args (argparse.Namespace): Command-line arguments containing input
        file paths and cutoff values.

    Raises:
        AssertionError: If the provided cutoff lengths do not match the
        available kmer lengths in the data.
    """
    # Read from --input if given, otherwise from STDIN
    if args.input:
        data = tpio.import_hdf(from_buffer=False, filename=args.input)
    else:
        data = tpio.import_hdf(from_buffer=True)

    # data is already a fully-formed dict[int -> DataFrame]; do NOT rebuild
    pamseqobj = pam.pamSeqExp(multikmerdict=data)
    kmdkeys = pamseqobj.multikmerdict.keys()

    selected = {}  # length -> selected k-mers; only for the BH selection
    if args.cutoff:
        cutoff = {int(key): value for key, value in args.cutoff.items()}
        if set(cutoff.keys()) != set(kmdkeys):
            raise ValueError(
                f"The --cutoff lengths {sorted(cutoff)} do not match the lengths available "
                f"in the input {sorted(kmdkeys)}."
            )
    else:
        cutoff = {}
        for lenval in kmdkeys:
            df = pamseqobj.multikmerdict[lenval]
            if args.selection == "bh" and "is_statistically_cut" in df.columns:
                mask = pamseqobj.selected_mask(
                    lenval, None, args.max_fraction, args.min_depletion, args.min_expected
                )
                selected[lenval] = df.loc[mask, "kmers"].tolist()
                if "ctl_raw" in df.columns:
                    warning = pam.coverage_warning(
                        lenval, pam.coverage_summary(df, args.min_expected), args.min_expected
                    )
                    if warning:
                        logging.warning(warning)
                # only where the line is drawn in the histogram: the weakest selected k-mer
                cutoff[lenval] = float(df.loc[mask, "zscore"].min()) if mask.any() else None
                logging.info(
                    "Length %d: %d k-mers are depleted beyond the threshold (BH q <= 0.05).",
                    lenval, int(mask.sum()),
                )
            else:
                if args.selection == "bh":
                    logging.warning(
                        "Length %d: the input has no significance column, so the automatic "
                        "z-score cutoff is used.", lenval,
                    )
                cutoff[lenval] = pamseqobj.find_breakpoint(length=lenval)
        logging.info(f"Cutoffs: {cutoff}")
    for lenval in kmdkeys:
        if lenval in selected:
            continue
        limited = pamseqobj.limit_cutoff(lenval, cutoff[lenval], args.max_fraction)
        if limited > cutoff[lenval]:
            logging.warning(
                "Length %d: cutoff raised from %.3f to %.3f to select at most %g%% of k-mers.",
                lenval, cutoff[lenval], limited, 100 * args.max_fraction,
            )
            cutoff[lenval] = limited

    pd_out = _create_directories(args.predict_out, map(str, kmdkeys))

    for lenval in kmdkeys:
        _mk_outputs(
            pamseqobj=pamseqobj, outdir=pd_out, lenval=lenval, cutoff=cutoff[lenval],
            selected=selected.get(lenval),
            legend_title=pam.selection_legend(args.min_depletion) if lenval in selected else None,
        )


def main(args: argparse.Namespace = None) -> None:
    """
    Executes the main workflow for identifying PAM/TAM sequences.

    This function initializes the argument parser, sets up logging, and
    executes the appropriate subcommand ('process' or 'predict') based on
    the provided command-line arguments.

    Args:
        args (argparse.Namespace, optional): Command-line arguments for
        unit testing. If not provided, arguments are parsed from sys.argv.

    Returns:
        None
    """
    parser = myparser()
    args = args or parser.parse_args()

    logger_setup(args.log)
    logging.info("Begin processing PAM/TAM sequencing libraries")
    logging.info(args)
    if args.subcommand == "process":
        pamexpobj, run_summ = process(args)
        log_run_summary(run_summ)
        export_results(pamexpobj, args.outfile)
    elif args.subcommand == "predict":
        predict(args)
    elif args.subcommand == "serve":
        import subprocess

        script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "app.py")
        port = str(getattr(args, "port", 8501))
        host = getattr(args, "host", "0.0.0.0")
        cmd = [
            sys.executable,
            "-m",
            "streamlit",
            "run",
            script,
            "--server.port=" + port,
            "--server.address=" + host,
        ]
        logging.info(f"Starting Streamlit: {' '.join(cmd)}")
        subprocess.run(cmd)


def log_run_summary(run_summ):
    """A helper function for logging FASQ processing info"""
    logging.info(
        "Control data: {} reads processed, {} contained targets.".format(
            run_summ["cont"]["tot"], run_summ["cont"]["targets"]
        )
    )
    logging.info(
        "Experimental data: {} reads processed, {} contained targets.".format(
            run_summ["exp"]["tot"], run_summ["exp"]["targets"]
        )
    )


def export_results(pamexpobj, outfile):
    """
    Export the results from a PamiPami experiment object to an HDF5 file or standard output.

    Parameters:
        pamexpobj: An object containing the multikmerdict attribute with results to export.
        outfile (str or None): Path to the output HDF5 file. If None, writes to standard output.
    """
    logging.info("Writing results to {}".format(outfile))
    if outfile:
        tpio.export_hdf(
            multikmerdict=pamexpobj.multikmerdict,
            to_buffer=False,
            filename=outfile,
        )
    else:
        sys.stdout.buffer.write(
            tpio.export_hdf(
                multikmerdict=pamexpobj.multikmerdict,
                to_buffer=True,
                filename="tamipami.h5",
            )
        )


if __name__ == "__main__":
    main()
