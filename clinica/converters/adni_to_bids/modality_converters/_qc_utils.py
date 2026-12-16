"""Rank candidates from one participant, one modality and one visit."""
from functools import cached_property
from pathlib import Path

import pandas as pd

from .._utils import load_clinical_csv

GO2_FILE = "MAYOADIRL_MRI_IMAGEQC_05_07_15"
ADNI3_FILE = "MAYOADIRL_MRI_QUALITY_ADNI3"
SERIES_KEY = ["rid", "study_id", "series_id"]
IMAGE_KEY = SERIES_KEY + ["image_id"]
PROCESSED_TYPES = ["Processed", "Pre-processed"]


def read_mayo_table(csv_dir: Path, filename: str) -> pd.DataFrame:
    """Give the two Mayo exports the same column names and ID types."""

    table = load_clinical_csv(csv_dir, filename)
    table.columns = table.columns.str.lower()
    table = table.rename(
        columns={
            "loni_study": "study_id",
            "loni_series": "series_id",
            "loni_image": "image_id",
            "series_quality": "grade",
        }
    )

    # GO/2 uses S and I prefixes. ADNI3 already uses numbers.
    for column in IMAGE_KEY:
        digits = table[column].astype("string").str.lstrip("SI")
        table[column] = pd.to_numeric(digits, errors="coerce")
        selected = table["series_selected"].astype("string").str.lower()
        table["chosen"] = selected.isin(["1", "1.0", "true"])
        table["grade"] = pd.to_numeric(table["grade"], errors="coerce")

    return table[IMAGE_KEY + ["grade", "chosen"]].dropna(subset=IMAGE_KEY)


def combine_mayo_tables(tables) -> pd.DataFrame:
    """Keep actual grades. Unmatched scans remain available as a fallback."""

    combined = pd.concat(tables, ignore_index=True)
    graded = combined[combined["grade"].isin([1, 2, 3, 4])].drop_duplicates()
    conflicts = graded.duplicated(IMAGE_KEY, keep=False)
    if conflicts.any():
        ids = graded.loc[conflicts, "image_id"].unique()
        raise ValueError(f"Conflicting Mayo decisions for images {ids}")
    return graded


def attach_mayo_grades(scans, grades):
    """Match originals by image. A derivative can have a different image ID."""

    decisions = ["grade", "chosen"]
    by_image = grades.set_index(IMAGE_KEY)[decisions]
    matched = scans.join(by_image, on=IMAGE_KEY, validate="m:1")
    processed = scans["image_type"].isin(PROCESSED_TYPES)
    needs_source = processed & matched["grade"].isna()
    if not needs_source.any():
        return matched

    # Only inherit a decision when the graded images in this series agree.
    sources = grades[SERIES_KEY + decisions].drop_duplicates()
    sources = sources.drop_duplicates(SERIES_KEY, keep=False)
    by_series = sources.set_index(SERIES_KEY)[decisions]
    inherited = scans.loc[needs_source].join(by_series, on=SERIES_KEY)
    matched.loc[needs_source, decisions] = inherited[decisions]
    return matched


def rank_mayo_scans(scans, grades):
    """A selected grade 4 is still unusable. Unknown grades sort last."""
    scored = attach_mayo_grades(scans, grades)
    eligible = scored[~scored["grade"].isin([4])].copy()
    eligible["unknown"] = eligible["grade"].isna()
    eligible["unselected"] = ~eligible["chosen"].isin([True])

    # False sorts first, so selected 3 T scans win equal-grade ties.
    eligible["other_field"] = eligible["MagneticFieldStrength"].ne(3.0)

    # Preserve Clinica's lowest series ID for otherwise equal processed scans.
    processed = eligible["image_type"].isin(PROCESSED_TYPES)
    eligible["processed_series"] = eligible["series_id"].where(processed)

    return eligible.sort_values(
        [
            "unknown",
            "unselected",
            "grade",
            "other_field",
            "processed_series",
            "image_id",
        ],
        ascending=[True, True, True, True, True, False],
    )


def rank_adni1_scans(scans, decisions):
    """Keep the original field preference, then use rank and acquisition time."""

    keys = SERIES_KEY + ["MagneticFieldStrength"]
    scored = scans.join(decisions, on=keys, validate="m:1")
    eligible = scored[~scored["PASS_balanced"].isin([0])].copy()
    eligible["unknown"] = eligible["PASS_balanced"].isna()

    # ADNI1 prefers 1.5 T. Ignore a missing or non-positive rank when sorting.
    eligible["other_field"] = eligible["MagneticFieldStrength"].ne(1.5)
    rank = eligible["rank"]
    eligible["positive_rank"] = rank.where(rank > 0)
    return eligible.sort_values(
        ["unknown", "other_field", "positive_rank", "seconds", "series_id", "image_id"]
    )


class MRIQualityControl:
    """One instance per path function. Load each QC source on first use."""

    def __init__(self, csv_dir: Path):
        self.csv_dir = csv_dir

    @cached_property
    def adni1(self):
        from ._adni1_qc import load_adni1_qc

        return load_adni1_qc(self.csv_dir)

    @cached_property
    def mayo_files(self):
        return [
            name
            for name in (GO2_FILE, ADNI3_FILE)
            if any(self.csv_dir.rglob(f"*{name}*.csv"))
        ]

    @cached_property
    def mayo(self):
        # Both exports can contain GO/2 scans.
        tables = [read_mayo_table(self.csv_dir, name) for name in self.mayo_files]
        return combine_mayo_tables(tables)

    def grades_for_subject(self, rid, phase):
        """A missing file is different from a missing grade for one image."""
        required = ADNI3_FILE if phase == "ADNI3" else GO2_FILE
        if required not in self.mayo_files:
            raise FileNotFoundError(f"{phase} requires {required}")
        return self.mayo[self.mayo["rid"] == rid]

    def rank_visit(self, scans, subject, phase):
        """Return the input rows in QC order, preserving their columns."""
        if scans.empty or phase == "ADNI4":
            return scans

        rid = int(subject.rsplit("_", 1)[-1])
        candidates = scans.assign(rid=rid)

        if phase == "ADNI1":
            ranked = rank_adni1_scans(candidates, self.adni1)

        elif phase in {"ADNIGO", "ADNI2", "ADNIGO/ADNI2", "ADNI3"}:
            grades = self.grades_for_subject(rid, phase)
            ranked = rank_mayo_scans(candidates, grades)

        else:
            raise ValueError(f"Unknown MRI phase {phase}")

        return ranked[scans.columns]

    def rank_legacy_visit(self, scans, subject, phase):
        """Translate just the QC fields. Keep Visit and VISIT untouched."""

        names = {
            "StudyID": "study_id",
            "STUDYID": "study_id",
            "SeriesID": "series_id",
            "SERIESID": "series_id",
            "ImageUID": "image_id",
            "IMAGEUID": "image_id",
            "MagStrength": "MagneticFieldStrength",
            "MAGSTRENGTH": "MagneticFieldStrength",
            "Orig/Proc": "image_type",
            "TYPE": "image_type",
        }

        renamed = scans.rename(columns=names).reset_index(drop=True)
        ranked = self.rank_visit(renamed, subject, phase)

        # Restore the original names and index, even if the labels repeat.
        return scans.iloc[ranked.index]
