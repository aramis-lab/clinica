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


def _rejected_adni1_series(table, failed) -> dict[int, set[int]]:
    """Store each rejected series once per participant."""
    mask = table["Phase"].eq("ADNI1") & failed
    rejected = table.loc[mask, ["RID", "LONIUID"]].dropna()

    # LONIUID is S123 in the QC tables and SeriesID is 123 in MPRAGEMETA.
    series = rejected["LONIUID"].astype(str).str.removeprefix("S")
    rejected["series_id"] = series.astype(int)
    return rejected.groupby("RID")["series_id"].agg(set).to_dict()


class MRIQualityControl:
    """One instance per path function. Load each QC source on first use."""

    def __init__(self, csv_dir: Path):
        self.csv_dir = csv_dir

    @cached_property
    def adni1_t1_failures(self):
        """Read MPRAGE ranks only when an ADNI1 T1 visit needs them."""

        table = load_clinical_csv(self.csv_dir, "MRIMPRANK")
        rank = pd.to_numeric(table["RANK"], errors="coerce")
        return _rejected_adni1_series(table, rank.isin([4, 5]))

    def rank_adni1_t1(self, scans: pd.DataFrame, subject: str) -> pd.DataFrame:
        """Keep unranked scans and preserve Clinica's T1 preferences."""

        rid = int(subject.rsplit("_", 1)[-1])
        rejected = self.adni1_t1_failures.get(rid, set())
        eligible = scans.loc[~scans["SeriesID"].isin(rejected)].copy()

        # The T1 selector handles Scaled, N3m and Original in that order.
        original = eligible["Orig/Proc"].eq("Original")
        eligible["other_field"] = eligible["MagStrength"].ne(1.5)
        eligible["processed_series"] = eligible["SeriesID"].where(~original)
        eligible["repeat"] = original & eligible["Sequence"].str.contains(
            "repeat", case=False, na=False
        )
        order = ["other_field", "processed_series", "repeat"]
        return eligible.sort_values(order)[scans.columns]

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
            # T1 uses rank_adni1_t1(). Other scans keep the highest image ID first.
            return scans.sort_values("image_id", ascending=False)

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
