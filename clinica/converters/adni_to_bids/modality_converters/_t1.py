"""Module for converting T1 of ADNI."""

from pathlib import Path
from typing import Any, Iterable, Optional

import pandas as pd

from .._modality import ADNIModalityConverter

__all__ = ["convert_t1"]


def convert_t1(
    source_dir: Path,
    csv_dir: Path,
    destination_dir: Path,
    conversion_dir: Path,
    subjects: Iterable[str],
    force_new_extraction: bool = False,
    n_procs: int = 1,
    **kwargs,
):
    """Convert T1 MR images of ADNI into BIDS format.

    Parameters
    ----------
    source_dir : Path
        The path to the ADNI directory.

    csv_dir : Path
        The path to the clinical data directory.

    destination_dir : Path
        The path to the destination BIDS directory.

    conversion_dir : Path
        The path to the TSV files including the paths to original images.

    subjects : List of str, optional
        List of subjects.

    force_new_extraction : bool
        If True, pre-existing images in the BIDS directory
        will be erased and extracted again.

    n_procs : int, optional
        The requested number of processes.
        If specified, it should be between 1 and the number of available CPUs.
        Default=1.
    """
    from clinica.utils.stream import cprint

    from .._utils import paths_to_bids

    cprint(
        (
            f"Calculating paths of {ADNIModalityConverter.T1.value} images. "
            f"Output will be stored in {conversion_dir}."
        ),
        lvl="info",
    )
    images = _compute_t1_paths(source_dir, csv_dir, subjects, conversion_dir)
    cprint(
        f"Paths of {ADNIModalityConverter.T1.value} images found. Exporting images into BIDS ...",
        lvl="info",
    )
    paths_to_bids(
        images,
        destination_dir,
        ADNIModalityConverter.T1,
        force_new_extraction=force_new_extraction,
        n_procs=n_procs,
    )
    cprint(msg=f"{ADNIModalityConverter.T1.value} conversion done.", lvl="debug")


def _compute_t1_paths(
    source_dir: Path,
    csv_dir: Path,
    subjects: Iterable[str],
    conversion_dir: Path,
) -> pd.DataFrame:
    """Compute the paths to T1 MR images and store them in a TSV file.

    Parameters
    ----------
    source_dir : Path
        The path to the ADNI directory.

    csv_dir : Path
        The path to the clinical data directory.

    subjects : list of str
        The subjects list.

    conversion_dir : Path
        The path to the TSV files including the paths to original images.

    Returns
    -------
    images : pd.DataFrame
        A dataframe with all the paths to the T1 MR images that will be converted into BIDS.
    """
    from .._utils import load_clinical_csv
    from ._image_path_utils import find_image_path
    from ._qc_utils import MRIQualityControl
    from ._visits_utils import visits_to_timepoints

    t1_dfs_list = []
    t1_df = _initialize_t1_df()

    adni_merge = load_clinical_csv(csv_dir, "ADNIMERGE")
    mprage_meta = load_clinical_csv(csv_dir, "MPRAGEMETA")
    qc = MRIQualityControl(csv_dir)

    # We will convert the images for each subject in the subject list
    for subject in subjects:
        # Filter ADNIMERGE, MPRAGE METADATA and QC for only one subject and sort the rows/visits by examination date
        adnimerge_subj = adni_merge[adni_merge.PTID == subject]
        adnimerge_subj = adnimerge_subj.sort_values("EXAMDATE")

        mprage_meta_subj = mprage_meta[mprage_meta.SubjectID == subject]
        mprage_meta_subj = mprage_meta_subj.sort_values("ScanDate")

        # Obtain corresponding timepoints for the subject visits
        visits = visits_to_timepoints(
            subject=subject,
            mri_list_subj=mprage_meta_subj,
            adnimerge_subj=adnimerge_subj,
            modality="T1",
            visit_field="Visit",
            scandate_field="ScanDate",
        )

        for visit_info in visits.keys():
            cohort = visit_info[1]
            timepoint = visit_info[0]
            visit_str = visits[visit_info]

            candidates = mprage_meta_subj[mprage_meta_subj.Visit == visit_str]

            if cohort == "ADNI1":
                ranked_scans = qc.rank_adni1_t1(candidates, subject)
            else:
                ranked_scans = qc.rank_legacy_visit(candidates, subject, cohort)

            if ranked_scans.empty:
                continue

            if cohort in ("ADNI1", "ADNIGO", "ADNI2", "ADNIGO/ADNI2"):
                selected_scan = _select_preferred_scan_for_subject_in_adni1go2(
                    subject, timepoint, visit_str, ranked_scans
                )

            elif cohort == "ADNI3":
                selected_scan = _select_preferred_scan_for_subject_in_adni3(
                    subject, timepoint, visit_str, ranked_scans
                )

            else:
                continue

            if selected_scan is not None:
                t1_dfs_list.append(pd.DataFrame(selected_scan, index=["i"]))

    if t1_dfs_list:
        t1_df = pd.concat(t1_dfs_list, ignore_index=True)

    # Removing known exceptions from images to convert
    if not t1_df.empty:
        error_indices = t1_df.index[
            t1_df.apply(
                lambda x: ((x.Subject_ID, x.VISCODE) in _get_known_conversion_errors()),
                axis=1,
            )
        ]
        t1_df.drop(error_indices, inplace=True)

    # Checking for images paths in filesystem
    images = find_image_path(t1_df, source_dir, modality="T1")
    images.to_csv(conversion_dir / "t1_paths.tsv", sep="\t", index=False)

    return images


def _initialize_t1_df() -> pd.DataFrame:
    return pd.DataFrame(
        columns=[
            "Subject_ID",
            "VISCODE",
            "Visit",
            "Sequence",
            "Scan_Date",
            "Study_ID",
            "Field_Strength",
            "Series_ID",
            "Image_ID",
            "Original",
        ]
    )


def _get_known_conversion_errors() -> Iterable[tuple[str, str]]:
    return [  # Eq_1
        ("031_S_0830", "m48"),
        ("100_S_0995", "m18"),
        ("031_S_0867", "m48"),
        ("100_S_0892", "m18"),
        ("003_S_6264", "m12"),
        ("011_S_4105", "m72"),
        # Empty folders
        # ('029_S_0845', 'm24'),
        # ('094_S_1267', 'm24'),
        # ('029_S_0843', 'm24'),
        # ('027_S_0307', 'm48'),
        # ('057_S_1269', 'm24'),
        # ('036_S_4899', 'm03'),
        # ('033_S_1016', 'm120'),
        # ('130_S_4984', 'm12'),
        # ('027_S_4802', 'm06'),
        # ('131_S_0409', 'bl'),
        # ('082_S_4224', 'm24'),
        # ('006_S_4960', 'bl'),
        # ('006_S_4960', 'm03'),
        # ('006_S_4960', 'm06'),
        # ('006_S_4960', 'm12'),
        # ('006_S_4960', 'm24'),
        # ('006_S_4960', 'm36'),
        # ('006_S_4960', 'm72'),
        # ('022_S_5004', 'bl'),
        # ('022_S_5004', 'm03'),
        # Several images: T1wa ...
        ("006_S_4485", "m84"),
        ("029_S_2395", "m72"),
        ("114_S_6039", "bl"),
        ("016_S_4952", "m48"),
    ]


def _select_preferred_scan_for_subject_in_adni1go2(
    subject_id: str,
    timepoint: str,
    visit_str: str,
    mprage_meta_subj: pd.DataFrame,
) -> Optional[dict[str, Any]]:
    """Select the preferred scan for a subject in a visit, given the subject belongs to ADNI 1, Go or 2 cohorts.

    Parameters
    ----------
    subject_id : str
        A string containing subject ID.

    timepoint : str
        A string of visit code in months.

    visit_str : str
        A string of visit name.

    mprage_meta_subj : pd.DataFrame
        A DataFrame of MPRAGE metadata of images corresponding to the subject.

    Returns
    -------
    dict or None:
        Dictionary containing selected scan information.
        Returns None if no scan found.
    """
    from clinica.utils.filemanip import replace_special_characters_with_symbol

    # Filter by processing stage without changing the order set by QC.
    filtered_mprage = _get_last_processed_scan_for_visit(mprage_meta_subj, visit_str)

    if filtered_mprage.empty:
        return _select_best_original_image(
            subject_id, timepoint, visit_str, mprage_meta_subj
        )

    scan = filtered_mprage.iloc[0]

    n3 = scan.Sequence.find("N3")
    # Sequence ends in 'N3' or in 'N3m'
    sequence = scan.Sequence[: n3 + 2 + int(scan.Sequence[n3 + 2] == "m")]
    sequence = replace_special_characters_with_symbol(sequence, symbol="_")

    return {
        "Subject_ID": subject_id,
        "VISCODE": timepoint,
        "Visit": visit_str,
        "Sequence": sequence,
        "Scan_Date": scan.ScanDate,
        "Study_ID": str(scan.StudyID),
        "Series_ID": str(scan.SeriesID),
        "Image_ID": str(scan.ImageUID),
        "Field_Strength": scan.MagStrength,
        "Original": False,
    }


def _get_last_processed_scan_for_visit(
    mprage_meta_subj: pd.DataFrame,
    visit_str: str,
    unwanted_series_id: Optional[tuple[str]] = None,
) -> pd.DataFrame:
    """Filter content of Dataframe containing MPRAGE metadata to obtain last processed image for the specified visit.

    Parameters
    ----------
    mprage_meta_subj : pd.DataFrame
        A DataFrame of MPRAGE metadata of images corresponding to the subject.

    visit_str : str
        The visit name.

    unwanted_series_id : tuple or str, optional
        Series ID of scans not passing QC.

    Returns
    -------
    pd.Dataframe
    """
    unwanted_series_id = unwanted_series_id or ()
    mprage_meta_subj = mprage_meta_subj[
        ~mprage_meta_subj.SeriesID.isin(unwanted_series_id)
    ]
    # Get the preferred scan (image series that has been Scaled)
    filtered_mprage = mprage_meta_subj[
        (mprage_meta_subj["Orig/Proc"] == "Processed")
        & (mprage_meta_subj.Visit == visit_str)
        & mprage_meta_subj.Sequence.str.endswith("Scaled", na=False)
    ]
    # If no preferred image found, get N3 processed image (N3m)
    if filtered_mprage.empty:
        filtered_mprage = mprage_meta_subj[
            (mprage_meta_subj["Orig/Proc"] == "Processed")
            & (mprage_meta_subj.Visit == visit_str)
            & mprage_meta_subj.Sequence.str.endswith("N3m", na=False)
        ]

    return filtered_mprage


def _select_preferred_scan_for_subject_in_adni3(
    subject_id: str,
    timepoint: str,
    visit_str: str,
    mprage_meta_subj: pd.DataFrame,
) -> Optional[dict[str, Any]]:
    """Select the preferred scan for a subject in a visit, given the subject belongs to ADNI 3 cohort.

    Parameters
    ----------
    subject_id : str
        A string containing subject ID.

    timepoint : str
        A string of visit code in months.

    visit_str : str
        A string of visit name.

    mprage_meta_subj : pd.DataFrame
        A DataFrame of MPRAGE metadata of images corresponding to the subject.

    Returns
    -------
    dict or None :
        Dictionary containing selected scan information.
        Returns None if no scan found.
    """
    from clinica.utils.filemanip import replace_special_characters_with_symbol
    from clinica.utils.stream import cprint

    filtered_scan = mprage_meta_subj[
        (mprage_meta_subj["Orig/Proc"] == "Original")
        & (mprage_meta_subj.Visit == visit_str)
        & mprage_meta_subj.Sequence.str.contains("accel", case=False, na=False)
        & ~mprage_meta_subj.Sequence.str.lower().str.endswith("_nd", na=False)
    ]
    if filtered_scan.empty:
        cprint(
            f"NO MPRAGE Meta for ADNI3: {subject_id} for visit {timepoint} - {visit_str}"
        )
        return None
    scan = filtered_scan.iloc[0]
    sequence = replace_special_characters_with_symbol(scan.Sequence, symbol="_")

    return {
        "Subject_ID": subject_id,
        "VISCODE": timepoint,
        "Visit": visit_str,
        "Sequence": sequence,
        "Scan_Date": scan.ScanDate,
        "Study_ID": str(scan.StudyID),
        "Series_ID": str(scan.SeriesID),
        "Image_ID": str(scan.ImageUID),
        "Field_Strength": scan.MagStrength,
        "Original": True,
    }


def _select_best_original_image(
    subject_id: str,
    timepoint: str,
    visit_str: str,
    mprage_meta_subj: pd.DataFrame,
) -> Optional[dict[str, Any]]:
    """Select the preferred scan for a subject in a visit, given the scan is not preprocessed.

    Parameters
    ----------
    subject_id : str
        A string containing subject ID.

    timepoint : str
        A string of visit code in months.

    visit_str : str
        A string of visit name.

    mprage_meta_subj : pd.DataFrame
        A DataFrame of MPRAGE metadata of images corresponding to the subject.

    Returns
    -------
    dict or None :
        Dictionary containing selected scan information.
        Returns None if no scan found.
    """
    from clinica.utils.filemanip import replace_special_characters_with_symbol
    from clinica.utils.stream import cprint

    mprage_meta_subj_orig = mprage_meta_subj[
        mprage_meta_subj["Orig/Proc"] == "Original"
    ]
    cond_mprage = (
        (mprage_meta_subj_orig.Visit == visit_str)
        & mprage_meta_subj_orig.Sequence.str.contains(
            "mprage|mp-rage|mp rage", case=False, na=False
        )
        & ~mprage_meta_subj_orig.Sequence.str.contains("2", na=False)
    )
    cond_spgr = (
        (mprage_meta_subj_orig.Visit == visit_str)
        & mprage_meta_subj_orig.Sequence.str.contains("spgr", case=False, na=False)
        & ~mprage_meta_subj_orig.Sequence.str.contains("acc", case=False, na=False)
    )
    filtered_scan = mprage_meta_subj_orig[cond_mprage | cond_spgr]

    if filtered_scan.empty:
        cprint(f"NO MPRAGE Meta: {subject_id} for visit {timepoint} - {visit_str}")
        return None
    scan = filtered_scan.iloc[0]
    sequence = replace_special_characters_with_symbol(scan.Sequence, symbol="_")

    return {
        "Subject_ID": subject_id,
        "VISCODE": timepoint,
        "Visit": visit_str,
        "Sequence": sequence,
        "Scan_Date": scan.ScanDate,
        "Study_ID": str(scan.StudyID),
        "Series_ID": str(scan.SeriesID),
        "Image_ID": str(scan.ImageUID),
        "Field_Strength": scan.MagStrength,
        "Original": True,
    }
