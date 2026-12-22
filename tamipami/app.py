#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""app: a TamiPami module for a Streamlit app interface to TamiPami

This app can process either:
- Two FASTQ files (forward reads for control and experimental samples, single-end mode)
- Four FASTQ files (forward and reverse reads for both control and experimental samples, paired-end mode)

You must provide either both reverse files (cont2 and exp2) for paired-end, or omit both for single-end.
"""

import os
import shutil
import tempfile
import logging

import matplotlib.pyplot as plt
import numpy as np

from tamipami.config import config
from tamipami import pam
from tamipami import fastq
from tamipami import degenerate
from tamipami import tpio
from tamipami._version import __version__
from tamipami.cli import logger_setup

# Streamlit re-executes this script on every interaction; configure logging once per process
# and append, so one user's rerun does not truncate the log for everyone.
LOGFILE = os.getenv(
    "TAMIPAMI_LOGFILE", os.path.join(tempfile.gettempdir(), "tamipami_streamlit.log")
)
_root_logger = logging.getLogger()
if not getattr(_root_logger, "_tamipami_configured", False):
    logger_setup(logfile=LOGFILE, filemode="a")
    _root_logger._tamipami_configured = True
logger = logging.getLogger(__name__)

import streamlit as st

ROOT_DIR = os.path.dirname(os.path.abspath(__file__))  # This is your Project Root


# Analytics code
ga_id = os.getenv("GA_MEASUREMENT_ID")

if ga_id:
    import json

    # st.components.v1.html renders in a sandboxed iframe, so Google Analytics would see the
    # page as about:srcdoc and may not send hits. The script below loads gtag.js into the
    # parent page instead (same origin), once per browser session.
    ga_snippet = f"""
    <script>
      const gaId = {json.dumps(ga_id)};
      const doc = window.parent.document;
      if (!doc.getElementById("ga-loader")) {{
        const loader = doc.createElement("script");
        loader.id = "ga-loader";
        loader.async = true;
        loader.src = "https://www.googletagmanager.com/gtag/js?id=" + encodeURIComponent(gaId);
        doc.head.appendChild(loader);
        const config = doc.createElement("script");
        config.text = "window.dataLayer = window.dataLayer || [];" +
          "function gtag(){{dataLayer.push(arguments);}}" +
          "gtag('js', new Date());" +
          "gtag('config', " + JSON.stringify(gaId) + ");";
        doc.head.appendChild(config);
      }}
    </script>
    """
    st.components.v1.html(ga_snippet, height=0)




# Define input parameters and widgets
apptitle = "TamiPami"
st.set_page_config(page_title=apptitle, page_icon=":material/genetics:")
st.logo(os.path.join(ROOT_DIR, "assets/ARS_UF_combined.png"), size="large")
st.image(os.path.join(ROOT_DIR, "assets/tami_postcard.jpeg"))
st.subheader("Identify the PAMs of new Cas enzymes or TAMs of TnpB endonucleases")

st.markdown(
    """
            ## Overview 
            When a new Cas or TnpB guided endonuclease is discovered or engineered, one of the first tasks is identifying its PAM or TAM recognition site. 
            This can be done by treating a pool of plasmid DNA containing a target site adjacent to a random region. The random regions containing 
            the PAM/TAM site are recognized and cut in the presence of the endonuclease and a guide RNA. These become depleted in the sequencing library. By comparing an uncut control library  to a cut 
            experimental library it is possible to identify the PAM/TAM site.  The method was introduced by [Walton et al. 2021]( https://doi.org/10.1038/s41596-020-00465-2).
            That work deposited the plasmid pools with [Addgene]( https://www.addgene.org/pooled-library/kleinstiver-ht-pamda/), making the lab protocol accessible.   
            
            This web application builds on the work by creating TamiPami, a Web application that simplifies the analysis of the sequencing data and adds rich interactive 
            visualizations for selecting the PAM/TAM site.

        """
)

with st.expander(label="Use Instructions", icon=":material/help_center:"):
    st.markdown(
        """
                1. **Upload your FASTQ files:**  
                   - For single-end: Upload only the forward reads for control and experimental samples (cont1 and exp1).  
                   - For paired-end: Upload both forward and reverse reads for control and experimental samples (cont1, cont2, exp1, exp2).  
                   - You must provide either both reverse files (cont2 and exp2) for paired-end, or omit both for single-end.
                2. Select the Addgene library used for the experiment. Or...
                3. If no library is selected, enter the target sequence and the orientation (5prime is PAM-Target, 3prime is Target-PAM (like spCas9)).
                4. Select the maximum length to analyze. You can compare all smaller lengths once you have analyzed the data
                5. Hit 'Submit'. This will process your files.
                6. After you have hit 'Submit' you can explore your data interactively. By default the k-mers that are statistically depleted (BH-adjusted p-value <= 0.05) are
                selected, and none are selected if no k-mer is significant. To choose a threshold yourself, switch the selection rule to "Z-score cutoff" and move the Zscore slider bar. 
                The selection updates the histogram of sequence zscores, the table of reads, the degenerate sequences created and the sequence motif.
                By default no more than the top 50% of k-mers can be selected; a lower cutoff is raised to that limit. Uncheck "Limit selection to the top 50% of k-mers" to remove it.
                7. Be sure to explore each length tab, to select the PAM/TAM site best supported by your data.
                8. Export the raw run data.

                If you need help or encounter errors please request support on the [Tamipami Github issues page](https://github.com/USDA-ARS-GBRU/tamipami/issues)   
    """
    )

@st.cache_resource
def load_example_zip() -> bytes:
    with open(os.path.join(ROOT_DIR, "assets/Example.zip"), "rb") as f:
        return f.read()


args = {}
with st.sidebar:
    with st.expander(label="Need test data for TamiPami?", icon=":material/genetics:"):
        st.markdown(
            """
                    Download the zip file `Example.zip` with the button below. It contains 4 files: 
                    - `example_cont1.fastq.gz`
                    - `example_cont2.fastq.gz`
                    - `example_exp1.fastq.gz`
                    - `example_exp2.fastq.gz`

                    Each file contains 250,000 reads. the "cont" files contain the forward and reverse reads for the
                    undigested "RTW554" plasmid pool library. Those are uploaded in the control forward and control reverse
                    boxes below. The "exp" files contain the forward and reverse reads for the **RTW554** library digested with
                    SpCas9 nuclease. The example data is a sample of the first 250,000 read pairs from NCBI SRA **SRR34761011**
                    (cont) and **SRR34761004** (exp).
                    """
        )
        st.download_button(
            label="Download example SpCas9 data",
            data=load_example_zip(),
            file_name="Example.zip",
            mime="application/zip",  # or "application/gzip" etc.,
            type="primary",
        )
    with st.form(key="newdata"):
        st.markdown("## Upload your FASTQ data")
        st.markdown(
            """
            - For **single-end**: Upload only the forward reads for control and experimental samples (cont1 and exp1).
            - For **paired-end**: Upload both forward and reverse reads for control and experimental samples (cont1, cont2, exp1, exp2).
            - You must provide either both reverse files (cont2 and exp2) for paired-end, or omit both for single-end.
            """
        )
        args["cont1"] = st.file_uploader(
            "Control library forward .fastq, .fq, .fastq.gz or .fq.gz file.",
            type=[".gz", ".fastq", ".fq"],
            key="cont1",
        )
        args["cont2"] = st.file_uploader(
            "Control library reverse .fastq, .fq, .fastq.gz or .fq.gz file (optional, required for paired-end).",
            type=[".gz", ".fastq", ".fq"],
            key="cont2",
        )
        args["exp1"] = st.file_uploader(
            "Experimental library forward .fastq, .fq, .fastq.gz or .fq.gz file.",
            type=[".gz", ".fastq", ".fq"],
            key="exp1",
        )
        args["exp2"] = st.file_uploader(
            "Experimental library reverse .fastq, .fq, .fastq.gz or .fq.gz file (optional, required for paired-end).",
            type=[".gz", ".fastq", ".fq"],
            key="exp2",
        )
        st.markdown("## Set your search settings")
        args["length"] = st.select_slider(
            "The maximum length of the PAM or TAM sequences",
            options=list(range(3, 6)),
            value=5,
            key="length",
        )
        args["library"] = st.selectbox(
            "The Addgene library pool. For custom pools use the --spacer and --orientation flags",
            ["RTW554", "RTW555", "RTW572", "RTW574"],
            index=None,
            key="library",
        )
        st.markdown("_OR_")
        args["spacer"] = st.text_input(
            "The spacer sequence for the guide RNA. Not needed if ---library is used",
            key="spacer",
        )
        args["orientation"] = st.selectbox(
            "The side of the spacer the PAM/TAM is on",
            ["3prime", "5prime"],
            index=None,
            key="orientation",
        )
        newrun = st.form_submit_button("Submit")


def write_input_file(datadir: str, stream, fname) -> str:
    """
    Writes a FASTQ file to the specified directory from a given stream.

    This function checks if the specified directory exists and is writable.
    If the directory does not exist, it creates it. The function then copies
    the content of the provided stream to the directory unchanged, named
    '<fname>.fastq.gz' if the stream is gzipped or '<fname>.fastq' otherwise.

    Parameters:
        datadir (str): The directory path where the file will be saved.
        stream: The input stream containing the file data.
        fname: The base name for the output file.

    Returns:
        str: The path of the written file.

    Raises:
        PermissionError: If the directory is not writable.
        IOError: If an I/O error occurs during file operations.
    """
    try:
        if not os.path.exists(datadir):
            os.makedirs(datadir)
        if not os.access(datadir, os.W_OK):
            raise PermissionError(f"Directory {datadir} is not writable.")

        # Check for gzip magic number (0x1f, 0x8b); plain FASTQ is written as-is
        magic = stream.read(2)
        stream.seek(0)
        is_gzipped = magic == b"\x1f\x8b"
        filename = os.path.join(datadir, f"{fname}.fastq.gz" if is_gzipped else f"{fname}.fastq")

        with open(filename, "wb") as temp1:
            shutil.copyfileobj(stream, temp1)
        stream.seek(0)
        return filename
    except (IOError, PermissionError) as e:
        st.exception(e)
        raise (e)


def save_input_files(datadir: str, args: dict) -> dict:
    """
    Save uploaded FASTQ files to the session directory.

    This function validates that either both reverse files (cont2 and exp2) are provided (paired-end),
    or both are omitted (single-end). It writes only the files that are present.

    Parameters:
        datadir (str): The directory path where the files will be saved.
        args (dict): Dictionary containing file upload objects.

    Returns:
        dict: Paths of the written files keyed by 'cont1', 'cont2', 'exp1', 'exp2' (None if absent).

    Raises:
        ValueError: If only one of cont2 or exp2 is provided.
        AssertionError: If required forward files are missing.
    """
    # Validation for paired-end vs single-end
    cont2_present = args.get("cont2") is not None
    exp2_present = args.get("exp2") is not None
    if (cont2_present and not exp2_present) or (exp2_present and not cont2_present):
        raise ValueError(
            "Invalid input: provide both reverse files (cont2 and exp2) for paired-end processing, or omit both for single-end."
        )
    # Always require forward files
    if args.get("cont1") is None or args.get("exp1") is None:
        raise AssertionError(
            "Both control and experimental forward files (cont1 and exp1) are required."
        )

    # Write files that are present
    paths = {}
    for key in ["cont1", "cont2", "exp1", "exp2"]:
        stream = args.get(key)
        paths[key] = write_input_file(datadir, stream, key) if stream is not None else None
    return paths


def parse_lib(args: dict) -> tuple[str]:
    if args["library"]:
        spacer = config["spacer_dict"][args["library"]]["spacer"]
        orientation = config["spacer_dict"][args["library"]]["orientation"]
    else:
        spacer = args["spacer"]
        orientation = args["orientation"]
    return spacer, orientation


def process_data(args):
    """
    Process control and experimental FASTQ files to generate a pamSeqExp object and run summary.

    You must provide either:
    - Only cont1 and exp1 for single-end mode (forward reads only)
    - Or all of cont1, cont2, exp1, exp2 for paired-end mode (forward and reverse reads)

    Raises:
        ValueError: If only one of cont2 or exp2 is provided.
        AssertionError: If required forward files are missing.
        Exception: For unexpected errors during processing.
    """
    # Uploads go to a private temp dir (removed on exit), not the package directory
    with tempfile.TemporaryDirectory(prefix="tamipami_") as datadir:
        try:
            return _process_uploaded(datadir, args)
        except Exception as e:
            logger.exception("Error processing uploaded FASTQ files")
            st.error(
                f"There was an error processing the FASTQ files, Please verify your input files."
            )
            raise e


def _process_uploaded(datadir: str, args: dict):
    """Save uploads to `datadir`, count PAM/TAM k-mers and build the pamSeqExp object."""
    paths = save_input_files(datadir, args)

    spacer, orientation = parse_lib(args)
    run_summ = {"cont": {}, "exp": {}}

    cont_raw, run_summ["cont"]["tot"], run_summ["cont"]["targets"] = fastq.process(
        fastq=paths["cont1"],
        fastq2=paths["cont2"],
        pamlen=args["length"],
        spacer=spacer,
        orientation=orientation,
    )
    exp_raw, run_summ["exp"]["tot"], run_summ["exp"]["targets"] = fastq.process(
        fastq=paths["exp1"],
        fastq2=paths["exp2"],
        pamlen=args["length"],
        spacer=spacer,
        orientation=orientation,
    )
    pamexpobj = pam.pamSeqExp(ctl=cont_raw, exp=exp_raw, position=orientation)
    pamexpobj.ensure_multikmerdict(mink=3)  # build once, explicitly
    return pamexpobj, run_summ


def update_slider(n, sliderkey):
    breakpoint = st.session_state.pamexpobj.find_breakpoint(length=n, type="zscore")
    st.session_state[sliderkey] = breakpoint


# Wrapper functions for caching


@st.cache_data
def compute_degenerate(filtered_kmers):
    """Return (degenerate codes, proven minimal) for the selected k-mers."""
    return tuple(degenerate.solve_degenerates(list(filtered_kmers)))


def main(args):
    if newrun:
        try:
            pamexpobj, run_summ = process_data(args)
        except (ValueError, AssertionError) as e:
            st.error(str(e))
            return
        st.session_state["run_summ"] = run_summ
        st.session_state["pamexpobj"] = pamexpobj
        st.session_state["run_args"] = args
        # Build the export once per run instead of on every rerun
        st.session_state["hdf_bytes"] = tpio.export_hdf(
            pamexpobj.multikmerdict, to_buffer=True, filename="tamipami.h5"
        )
        for key in pamexpobj.multikmerdict.keys():
            slider_key = f"slider_{key}"
            breakpoint_val = pamexpobj.find_breakpoint(length=key, type="zscore")
            st.session_state[slider_key] = float(breakpoint_val)

    if "pamexpobj" in st.session_state:
        run_args = st.session_state.get("run_args", args)
        spacer, orientation = parse_lib(run_args)
        st.markdown("## Library information")
        if run_args.get("library"):
            st.write("Plasmid Library: {}".format(run_args["library"]))
        st.write("Library spacer sequence: {}".format(spacer))
        st.write("PAM/TAM orientation: {}".format(orientation))
        if orientation == "5prime":
            st.image(os.path.join(ROOT_DIR, "assets/5prime.jpg"))
            st.write(
                "image from [Walton et al. 2021]( https://doi.org/10.1038/s41596-020-00465-2)"
            )
        elif orientation == "3prime":
            st.image(os.path.join(ROOT_DIR, "assets/3prime.jpg"))
            st.write(
                "image from [Walton et al. 2021]( https://doi.org/10.1038/s41596-020-00465-2)"
            )

        limit_selection = st.checkbox(
            f"Limit selection to the top {pam.MAX_SELECTED_FRACTION:.0%} of k-mers",
            value=True,
            key="limit_selection",
            help=(
                "Raises any cutoff that would select more than half of the k-mers of a length. "
                "Even near-PAMless nucleases such as SpRY prefer NRN, which excludes about half of "
                "all k-mers, and smaller selections give degenerate sequences that are found "
                "faster and are proven to be the smallest set."
            ),
        )

        selection_mode = st.radio(
            "Selection rule",
            ["Depleted beyond a threshold (BH q <= 0.05)", "Z-score cutoff (slider)"],
            index=0,
            horizontal=True,
            key="selection_mode",
            help=(
                "The default selects the k-mers that are depleted by more than the minimum depletion "
                "(Benjamini-Hochberg adjusted p-value <= 0.05) among the k-mers abundant enough to "
                "test, and selects none if no k-mer qualifies. "
                "The slider instead selects every k-mer at or above a z-score you choose."
            ),
        )
        use_bh = selection_mode.startswith("Depleted")
        min_depletion, min_expected = pam.MIN_DEPLETION, pam.MIN_EXPECTED
        if use_bh:
            c1, c2 = st.columns(2)
            with c1:
                min_depletion = st.number_input(
                    "Minimum depletion", min_value=0.0, max_value=0.99, value=pam.MIN_DEPLETION,
                    step=0.05, key="min_depletion",
                    help="A k-mer is called only if it is depleted by more than this fraction relative to "
                         "the uncut k-mers. 0 tests for any depletion; lower it when the assay depletes "
                         "strong sites only partly (short incubations).",
                )
            with c2:
                min_expected = st.number_input(
                    "Detection limit (expected reads)", min_value=0.0, value=float(pam.MIN_EXPECTED),
                    step=10.0, key="min_expected",
                    help="Only k-mers whose expected experimental read count with no depletion is at "
                         "least this are tested. Below it a depletion cannot be told from counting noise.",
                )

        length_keys = list(st.session_state.pamexpobj.multikmerdict.keys())
        tablabels = [f"Length {x}" for x in length_keys]
        tabs = st.tabs(tablabels)

        for tab, key in zip(tabs, length_keys):
            with tab:
                df = st.session_state.pamexpobj.multikmerdict[key]
                slider_key = f"slider_{key}"

                if slider_key not in st.session_state:
                    breakpoint_val = st.session_state.pamexpobj.find_breakpoint(length=key, type="zscore")
                    st.session_state[slider_key] = float(breakpoint_val)

                bh_mask = None
                if use_bh and "ctl_raw" in df.columns:
                    bh_mask = st.session_state.pamexpobj.selected_mask(
                        key, None, pam.MAX_SELECTED_FRACTION if limit_selection else None,
                        min_depletion, min_expected,
                    )
                    cutoff = float(df.loc[bh_mask, "zscore"].min()) if bh_mask.any() else None
                    warning = pam.coverage_warning(key, pam.coverage_summary(df, min_expected), min_expected)
                    if warning:
                        st.warning(warning)
                    st.caption(
                        f"{int(bh_mask.sum())} of {len(df)} k-mers are depleted by more than "
                        f"{min_depletion:.0%} (BH-adjusted p-value <= 0.05, tested above {min_expected:g} "
                        "expected reads). The line in the histogram "
                        "marks the weakest selected k-mer."
                    )
                else:
                    slider, slidebutton = st.columns(
                        spec=[0.8, 0.2], vertical_alignment="center"
                    )
                    with slider:
                        st.slider(
                            label="Select the Zscore cutoff:",
                            min_value=float(df["zscore"].min()),
                            max_value=float(df["zscore"].max()),
                            key=slider_key,
                        )
                    with slidebutton:
                        st.button(
                            "Auto Split",
                            on_click=update_slider,
                            kwargs={"n": key, "sliderkey": slider_key},
                            key=f"autosplit_{key}",
                        )

                    cutoff = (
                        st.session_state[slider_key]
                        if slider_key in st.session_state
                        else float(df["zscore"].min())
                    )
                    if limit_selection:
                        limited = st.session_state.pamexpobj.limit_cutoff(length=key, cutoff=cutoff)
                        if limited > cutoff:
                            st.info(
                                f"The cutoff was raised from {cutoff:.2f} to {limited:.2f} so that "
                                f"only the top {pam.MAX_SELECTED_FRACTION:.0%} of k-mers are selected.",
                                icon=":material/filter_alt:",
                            )
                            cutoff = limited

                if bh_mask is not None:
                    plot_mask, legend_title = bh_mask, pam.selection_legend(min_depletion)
                else:
                    plot_mask = (df["zscore"] >= cutoff).to_numpy() if cutoff is not None else np.ones(len(df), dtype=bool)
                    legend_title = f"z-score >= {cutoff:.2f}" if cutoff is not None else "All k-mers"
                althist = tpio.histogram_plot(
                    df,
                    maxbins=config["histogram_bins"],
                    cutoff=cutoff,  # Always pass the cutoff, even on tab change
                    selected=plot_mask,
                    legend_title=legend_title,
                )

                hist, degenerates = st.columns(
                    spec=[0.8, 0.2], vertical_alignment="center"
                )
                with hist:
                    st.altair_chart(althist)
                if bh_mask is not None:
                    filtered_df = df[bh_mask]
                else:
                    filtered_df = df[df["zscore"] >= cutoff] if cutoff is not None else df
                with degenerates:
                    if filtered_df.empty:
                        st.info("No k-mers are depleted beyond the threshold at this length.")
                    else:
                        try:
                            dseqs, proven = compute_degenerate(filtered_df["kmers"].tolist())
                            st.dataframe({"PAM/TAM site": dseqs}, hide_index=True)
                            if not proven:
                                st.caption(
                                    ":material/info: These sequences cover the selection exactly, "
                                    "but are not verified as the smallest possible set: the solver "
                                    "reached its time limit first. Selecting fewer k-mers usually "
                                    "allows a verified result.",
                                )
                        except Exception:
                            logger.exception("Degenerate sequence calculation failed")
                            st.warning("Could not compute degenerate sequences for this selection.")

                st.subheader(f" Review filtered data for length {key}:")
                column_config = {
                    "kmers": st.column_config.TextColumn("k-mer", help="The k-mer sequence which may contain a PAM/TAM recognition sequence"),
                    "ctl_raw": st.column_config.NumberColumn("Control Raw", format="%d", help="The raw read count for the k-mer in the control library"),
                    "exp_raw": st.column_config.NumberColumn("Exp Raw", format="%d", help="The raw read count for the k-mer in the experimental library"),
                    "ctl_clr": st.column_config.NumberColumn("Control CLR", format="%.2f", help="The Centered Log-Ratio (CLR, base e) normalized read count for the k-mer in the control library"),
                    "exp_clr": st.column_config.NumberColumn("Exp CLR", format="%.2f", help="The normalized read count for the k-mer in the experimental library"),
                    "diff": st.column_config.NumberColumn("Difference", format="%.2f", help="The difference in CLR values: control minus experimental libraries (positive values indicate depletion)"),
                    "zscore": st.column_config.NumberColumn("Z-score", format="%.2f", help="The z-score for the k-mer, calulated from s.d and mean of a folded distribution of the uncut peak  ",),
                    "pvalue": st.column_config.NumberColumn("p-value", format="%.3e", help="The p-value for the k-mer"),
                    "p_adjust_BH": st.column_config.NumberColumn("p-adj (BH)", format="%.3e", help="The Benjamini-Hochberg adjusted p-value of the plain test for any depletion (delta = 0) over all k-mers. The selection uses a stricter test (depleted by more than the minimum depletion, tested k-mers only), so a k-mer can have a small value here and not be selected."),
                    "is_statistically_cut": st.column_config.CheckboxColumn("Stat Cut", help="Plain significance: BH-adjusted p-value <= 0.05 for any depletion (delta = 0). It is not the selection; this table lists the selected k-mers."),
                    "true_percent_depleted": st.column_config.NumberColumn("True Depleted %", format="%.1f%%", help="The percentage of uncorrected depleted k-mers"),
                    "shrunk_percent_depleted": st.column_config.NumberColumn("Shrunk Depleted %", format="%.1f%%", help="The depletion percentage for k-mers that pass the plain significance test (BH-adjusted p-value <= 0.05 for any depletion, and Z-score > 0); all other k-mers are set to 0. This does not apply the minimum depletion or detection limit."),
                }
                st.dataframe(
                    filtered_df,
                    column_config=column_config,
                    hide_index=True,
                    width='stretch',
                )

                st.subheader(
                    f" Review sequence motif for length {key} and selected cutoff:"
                )
                if filtered_df.empty:
                    st.write("No k-mers are selected, so there is no motif to show.")
                else:
                    logo = st.session_state.pamexpobj.make_logo(
                        length=key,
                        cutoff=cutoff,
                        score_type="zscore",
                        above=False,
                        kmers=filtered_df["kmers"].tolist() if bh_mask is not None else None,
                    )

                    st.pyplot(logo)
                    plt.close(logo)  # free the figure; Streamlit reruns would otherwise leak one per tab

        st.divider()
        st.markdown(
            """
            ### Data Export
            Data from the run can be exported as a HDF5 file for further analysis.  This file contains the 
            unfiltered data tables for each length. It does not contain the selected cutoffs, plots 
            or degenerate sequences. Those can be downloaded by selecting the elements on the screen.
            """
        )
        st.download_button(
            label="📥 Download the full run data as a HDF5 file",
            data=st.session_state["hdf_bytes"]
            if "hdf_bytes" in st.session_state
            else tpio.export_hdf(
                st.session_state.pamexpobj.multikmerdict,
                to_buffer=True,
                filename="tamipami.h5",
            ),
            file_name="tamipami.h5",
            mime="application/x-hdf5",
            key=f"download",
        )


if __name__ == "__main__":
    main(args)
    with st.expander(label="CCO Licence Information", icon=":material/copyright:"):
        st.write(
            """
                As a work of the United States government, [USDA Agricultural Research Service](https://www.ars.usda.gov/), this project is in the public domain within the United States of America under 17 U.S.C. 105.
                Additionally, we waive copyright and related rights in the work worldwide through the CC0 1.0 Universal public domain dedication.
                ## CC0 1.0 Universal Summary
                This is a human-readable summary of the [Legal Code (read the full text)](https://creativecommons.org/publicdomain/zero/1.0/legalcode).
                ### No Copyright
                The person who associated a work with this deed has dedicated the work to the public domain by waiving all of their rights to the work worldwide under copyright law, including all related and neighboring rights, to the extent allowed by law.
                You can copy, modify, distribute, and perform the work, even for commercial purposes, all without asking permission.
                ### Other Information
                In no way are the patent or trademark rights of any person affected by CC0, nor are the rights that other persons may have in the work or in how the work is used, such as publicity or privacy rights.
                Unless expressly stated otherwise, the person who associated a work with this deed makes no warranties about the work, and disclaims liability for all uses of the work, to the fullest extent permitted by applicable law. When using or citing the work, you should not imply endorsement by the author or the affirmer.
                """
        )
    with st.expander(label="Citation", icon=":material/ink_pen:"):
        st.write(
            "TAMIPAMI: Software and methods for PAM/TAM identification in CRISPR and OMEGA gene editing systems. Carlos Orosco, Piyush K. Jain, Adam R. Rivers. bioRxiv 2026.05.15.725432; doi: https://doi.org/10.64898/2026.05.15.725432"
        )
        st.write(
            "[Tamipami Github repository](https://github.com/USDA-ARS-GBRU/tamipami)"
        )
st.write("Tamipami version {}".format(__version__))
