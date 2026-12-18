"""MRI quality control for the ADNI converter."""
from functools import cached_property
from pathlib import Path
from typing import Optional, Sequence

import pandas as pd

from .._utils import load_clinical_csv

__all__ = ["MRIQualityControl", "select_image_qc"]

GO2_FILE = "MAYOADIRL_MRI_IMAGEQC_05_07_15"
ADNI3_FILE = "MAYOADIRL_MRI_QUALITY_ADNI3"
SERIES_KEY = ["rid", "loni_study", "loni_series"]
IMAGE_KEY = SERIES_KEY + ["loni_image"]
QC_COLUMNS = ["series_quality", "series_selected"]


def _load_mayo_mri_qc(csv_dir: Path, filename: str) -> pd.DataFrame:
    """Use the original Mayo column names for both exports."""
    mayo_mri_qc = load_clinical_csv(csv_dir, filename)
    mayo_mri_qc.columns = mayo_mri_qc.columns.str.lower()
    for column in IMAGE_KEY:
        ids = mayo_mri_qc[column].astype("string").str.lstrip("SI")
        mayo_mri_qc[column] = pd.to_numeric(ids, errors="coerce")

    selected = mayo_mri_qc.series_selected.astype("string").str.lower()
    mayo_mri_qc["series_selected"] = selected.isin(["1", "1.0", "true"])
    series_quality = pd.to_numeric(mayo_mri_qc.series_quality, errors="coerce")
    mayo_mri_qc["series_quality"] = series_quality
    graded = series_quality.isin([1, 2, 3, 4])

    return mayo_mri_qc.loc[graded, IMAGE_KEY + QC_COLUMNS].dropna(subset=IMAGE_KEY)


class MRIQualityControl:
    """Read each file only when a visit needs it."""

    def __init__(self, csv_dir: Path):
        self.csv_dir = csv_dir

    @cached_property
    def mri_quality(self) -> pd.DataFrame:
        """Only ADNI1 T1 scans use MRIMPRANK."""
        mri_quality = load_clinical_csv(self.csv_dir, "MRIMPRANK")
        mri_quality["RANK"] = pd.to_numeric(mri_quality.RANK, errors="coerce")
        return mri_quality[mri_quality.Phase == "ADNI1"]

    @cached_property
    def mayo_files(self):
        return [
            name
            for name in (GO2_FILE, ADNI3_FILE)
            if any(self.csv_dir.rglob(f"*{name}*.csv"))
        ]

    @cached_property
    def mayo_mri_qc(self):
        """Index exact images and series with a single agreed QC decision."""
        tables = [_load_mayo_mri_qc(self.csv_dir, name) for name in self.mayo_files]
        mayo_mri_qc = pd.concat(tables, ignore_index=True).drop_duplicates()
        by_image = mayo_mri_qc.set_index(IMAGE_KEY, verify_integrity=True)

        # A processed image can have a different ID from its source.
        series = mayo_mri_qc[SERIES_KEY + QC_COLUMNS].drop_duplicates()
        unique_series = series.drop_duplicates(SERIES_KEY, keep=False)
        by_series = unique_series.set_index(SERIES_KEY)

        return by_image.to_dict("index"), by_series.to_dict("index")

    def get_mayo_mri_qc_subj(self, subject_id, cohort, visit_mri_list):
        """Match QC to every candidate for one subject and visit."""
        if cohort == "ADNI4":
            return None  # The MRI Core has already chosen the image.
        if cohort == "ADNI1" or visit_mri_list.empty:
            return pd.DataFrame()  # No Mayo QC for ADNI1.
        if cohort not in {"ADNIGO", "ADNI2", "ADNIGO/ADNI2", "ADNI3"}:
            raise ValueError(f"Unknown MRI phase {cohort}")

        required = ADNI3_FILE if cohort == "ADNI3" else GO2_FILE
        if required not in self.mayo_files:
            raise FileNotFoundError(f"{cohort} requires {required}")

        # MPRAGEMETA and MRILIST use different spellings for the same fields.
        scans = visit_mri_list.rename(columns=str.upper)
        scans = scans.rename(columns={"ORIG/PROC": "TYPE"})
        rid = int(subject_id.rsplit("_", 1)[-1])
        by_image, by_series = self.mayo_mri_qc
        images_qc = []
        for scan in scans.itertuples():
            series = (rid, scan.STUDYID, scan.SERIESID)
            processed = scan.TYPE in ("Processed", "Pre-processed")
            qc = by_image.get(series + (scan.IMAGEUID,))
            if qc is None and processed:
                qc = by_series.get(series)
            images_qc.append(
                {
                    "loni_image": scan.IMAGEUID,
                    "series_quality": qc["series_quality"] if qc else None,
                    "series_selected": qc["series_selected"] if qc else False,
                    "other_field": scan.MAGSTRENGTH != 3.0,
                    "processed_series": scan.SERIESID if processed else None,
                }
            )
        return pd.DataFrame(images_qc)


def select_image_qc(
    id_list: Sequence[int | str], mri_qc_subj: Optional[pd.DataFrame]
) -> Optional[int]:
    """Choose one image ID from the visit's matched QC rows."""
    if len(id_list) == 0:
        return None

    int_ids = [int(imageuid) for imageuid in id_list]

    if mri_qc_subj is None:  # ADNI4
        return int_ids[0]

    if mri_qc_subj.empty:  # ADNI1 outside T1x
        return max(int_ids)

    images_qc = mri_qc_subj[mri_qc_subj.loni_image.isin(int_ids)]
    images_not_rejected = images_qc[~images_qc.series_quality.isin([4])]

    if images_not_rejected.empty:
        return None

    # Selected first, then the best grade. Missing grades sort last.
    images_best_qc = images_not_rejected.sort_values(
        [
            "series_selected",
            "series_quality",
            "other_field",
            "processed_series",
            "loni_image",
        ],
        ascending=[False, True, True, True, False],
    )
    selected_image = images_best_qc.iloc[0].loni_image
    return int(selected_image)
