"""Estimate historical ADNI1 PASS using the six current QC exports."""

import re
from pathlib import Path

import pandas as pd

from .._utils import load_clinical_csv

STUDY = ["RID", "LONISID", "FLDSTRENG"]
SERIES = STUDY + ["LONIUID"]
PARTICIPANT_SERIES = ["RID", "LONIUID"]
FAMILY = STUDY + ["family"]


def read_adni1(csv_dir, name):
    table = load_clinical_csv(csv_dir, name)
    return table.loc[table["Phase"] == "ADNI1"].copy()


def protocol_series(csv_dir):
    """Keep one record per series, including failures absent from MRIQC."""
    protocol = read_adni1(csv_dir, "MRIPROT")
    protocol["protocol_failure"] = protocol["PASS"].eq(0)
    return protocol.groupby(SERIES, as_index=False).agg(
        protocol_failure=("protocol_failure", "any"),
        description=("SERIESDESC", "first"),
        number=("SERIESNUMB", "min"),
    )


def series_ranks(csv_dir):
    """A disputed rank is unknown, but the rank record still identifies T1."""
    ranks = read_adni1(csv_dir, "MRIMPRANK")
    grouped = ranks.groupby(PARTICIPANT_SERIES)["RANK"]
    result = grouped.first().where(grouped.nunique() == 1).to_frame("rank")
    result["has_rank_record"] = True
    return result


def acquisition_details(csv_dir):
    """Use MRIQC for geometry and timing only."""
    metadata = load_clinical_csv(csv_dir, "MRIQC")
    scans = metadata.loc[metadata["MRIProtocolPhase"] == "ADNI1"].copy()
    scans["RID"] = scans["ParticipantID"].str.split("_").str[-1].astype(int)
    scans["LONIUID"] = "S" + scans["LONISeries"].astype(str)
    priority = {"T1w": 0, "PDT2": 1, "T2w": 2}
    scans["priority"] = scans["SeriesType"].map(priority).fillna(3)
    scans["image"] = scans["LONIImage"].astype(str)
    scans = scans.sort_values(["priority", "SeriesNumber", "image"])
    scans = scans.drop_duplicates(PARTICIPANT_SERIES)
    return scans.set_index(PARTICIPANT_SERIES)[
        [
            "SeriesType",
            "SeriesTime",
            "SeriesNumber",
            "AcquisitionType",
            "AcquisitionPlane",
            "NumberVolumes",
            "SlicesPerVolume",
        ]
    ]


def study_notes(table):
    comments = table["COMMENTS"].fillna("").str.strip().str.lower()
    return table.assign(notes=comments).groupby(STUDY)["notes"].agg(" ".join)


def add_study_information(series, csv_dir):
    inclusion = read_adni1(csv_dir, "MRINCLUSIO")
    processing = read_adni1(csv_dir, "MRIMPPRO")
    inclusion["rescan"] = inclusion["RESCAN"].eq(1)
    inclusion["failed_study"] = inclusion["PASS"].eq(0)
    flags = inclusion.groupby(STUDY)[["rescan", "failed_study"]].any()
    series = series.join(flags, on=STUDY)
    series = series.join(study_notes(inclusion).rename("inclusion"), on=STUDY)
    return series.join(study_notes(processing).rename("processing"), on=STUDY)


def used_in_serial_comparison(series, csv_dir):
    """Both the current and baseline scans count as serial evidence."""

    serial = read_adni1(csv_dir, "MRISERIAL")
    baseline = serial[["RID", "BLLONIUID"]].rename(columns={"BLLONIUID": "LONIUID"})
    used = pd.concat([serial[PARTICIPANT_SERIES], baseline])
    keys = pd.MultiIndex.from_frame(series[PARTICIPANT_SERIES])
    return keys.isin(pd.MultiIndex.from_frame(used))


def classify_sequences(series):
    description = series["description"]
    series["is_t1"] = (
        series["has_rank_record"].eq(True)
        | series["SeriesType"].eq("T1w")
        | description.str.contains("MP.?R|SPGR|T1", case=False, na=False)
    )
    series["is_pd"] = description.str.contains("PD|TSE|FSE", case=False, na=False)
    series["family"] = "other"
    series.loc[series["is_pd"], "family"] = "pd"
    series.loc[series["is_t1"], "family"] = "t1"


def order_acquisitions(series):
    """Use series numbers for the whole family if any time is missing."""

    times = pd.to_timedelta(series["SeriesTime"], errors="coerce")
    series["seconds"] = times.dt.total_seconds()
    series["number"] = series["SeriesNumber"].fillna(series["number"])
    grouped = series.groupby(FAMILY)["seconds"]
    complete = grouped.transform("count").eq(grouped.transform("size"))
    series["order"] = series["seconds"].where(complete, series["number"])
    columns = FAMILY + ["order", "number", "LONIUID"]
    return series.sort_values(columns).reset_index(drop=True)


def add_study_counts(series):
    """Count repeats within each study and field strength before selecting images."""
    series["rank_one"] = series["rank"].eq(1)
    series["top_two"] = series["rank"].isin([1, 2])
    study = series.groupby(STUDY)
    series["extra_t1"] = study["is_t1"].transform("sum").gt(2)
    series["multiple_pd"] = study["is_pd"].transform("sum").gt(1)
    series["has_first"] = study["rank_one"].transform("any")
    series["has_top_two"] = study["top_two"].transform("any")
    series["max_rank"] = study["rank"].transform("max")


def technical_failures(series):
    bad_t1 = series["SlicesPerVolume"].lt(100) | series["AcquisitionType"].eq("2D")
    bad_pd = series["NumberVolumes"].gt(2) | series["AcquisitionPlane"].eq("Sagittal")
    return (
        series["protocol_failure"]
        | (series["is_t1"] & bad_t1)
        | (series["is_pd"] & bad_pd)
    )


def named_series(notes, identifiers, suffix=""):
    """Match complete series IDs so S12 cannot match S123."""
    matches = [
        bool(re.search(rf"\b{re.escape(uid.lower())}\b" + suffix, note))
        for uid, note in zip(identifiers, notes)
    ]
    return pd.Series(matches, index=notes.index, dtype=bool)


def unnegated_failure(notes):
    """Ignore common phrases such as 'did not fail'."""
    negation = r"not (?:\w+ ){0,3}fail|didn.t fail|no fail|would not|doesn.t fail"
    return notes.str.contains("fail") & ~notes.str.contains(negation)


def t1_comments(series, notes, severe):
    artifact = notes.str.contains(
        "severe artif|nose wrap|inadequate (?:brain )?cover|poor snr"
    )
    concern = unnegated_failure(notes) | artifact
    named = named_series(notes, series["LONIUID"])
    t1_mentioned = notes.str.contains(r"mp.?r|t1\b") & series["rank"].eq(2)
    return series["is_t1"] & ((named & concern) | (t1_mentioned & (concern | severe)))


def pd_comments(series, notes, severe, motion):
    all_scans = notes.str.contains(
        "all (?:the )?scans|all (?:the )?series|all acquisitions"
    )
    rescan = series["rescan"].eq(True)
    pd_terms = r"(?:t2|tse|fse|dual|pd/)"
    pd_mentioned = notes.str.contains(pd_terms + ".{0,30}fail|fail.{0,30}" + pd_terms)
    return series["is_pd"] & (
        (pd_mentioned & unnegated_failure(notes))
        | ((all_scans | rescan) & severe)
        | (all_scans & motion & series["max_rank"].ge(4))
    )


def comment_failures(series, notes, motion):
    # A direct statement about a series applies to every sequence type.
    phrase = r"\s+(?:is (?:a )?)?(?:fail(?:s|ed)?|unusable)\b"
    explicit = named_series(notes, series["LONIUID"], phrase)
    severe = notes.str.contains("severe motion")
    low_signal = notes.str.contains("poor snr|low snr")
    repeat_requested = series["rescan"].eq(True) & (series["extra_t1"] | low_signal)
    failed_with_motion = series["rank"].eq(3) & series["failed_study"].eq(True) & motion
    return (
        explicit
        | t1_comments(series, notes, severe)
        | pd_comments(series, notes, severe, motion)
        | repeat_requested
        | failed_with_motion
    )


def rank_two_failures(series, family):
    # A missing acquisition time cannot establish a 15-minute gap.
    times = family["seconds"]
    gap = times.diff().ge(900) | (-times.diff(-1)).ge(900)
    return (
        series["rank"].eq(2)
        & series["extra_t1"]
        & series["has_first"]
        & series["max_rank"].eq(2)
        & (family.cumcount().eq(0) | gap)
    )


def rank_three_failures(series, motion, another_failure):
    repeat = series["description"].str.contains("rep|rpt|redo", case=False, na=False)
    repeated_t1 = repeat & (series["has_first"] | series["extra_t1"])
    concern = series["processing"].isna() | motion | repeated_t1
    return (
        series["rank"].eq(3)
        & series["has_top_two"]
        & concern
        & (~series["serial"] | series["extra_t1"])
        & ~another_failure
    )


def repeated_pd_failures(series, family, notes, motion, another_failure):
    """Interpret earlier and last acquisitions separately for repeated PD scans."""

    last = family.cumcount(ascending=False).eq(0)
    short_gap = family["seconds"].diff().lt(300)
    concern = motion | series["processing"].isna()
    pd_note = notes.str.contains("fse|tse|pd.?t|axial|t2|dual")
    earlier_scan = ~last & (~another_failure | concern)
    final_scan = last & ~another_failure & ~short_gap & (concern | pd_note)
    return series["is_pd"] & series["multiple_pd"] & (earlier_scan | final_scan)


def balanced_failures(series):
    notes = series["inclusion"].fillna("") + " " + series["processing"].fillna("")
    motion = notes.str.contains("motion|movem|blur")
    series["technical"] = technical_failures(series)
    family = series.groupby(FAMILY)
    count = family["technical"].transform("sum")
    # For each scan, check whether a different scan in its family failed.
    another_failure = count.gt(series["technical"].astype(int))
    unusual_pd = (
        series["is_pd"]
        & series["SeriesType"].notna()
        & series["AcquisitionType"].ne("2D")
        & series["max_rank"].ge(4)
    )
    return (
        series["technical"]
        | series["rank"].isin([4, 5])
        | unusual_pd
        | comment_failures(series, notes, motion)
        | rank_two_failures(series, family)
        | rank_three_failures(series, motion, another_failure)
        | repeated_pd_failures(series, family, notes, motion, another_failure)
    )


def load_adni1_qc(csv_dir: Path) -> pd.DataFrame:
    """Evaluate every series before restricting the inventory to a visit."""

    series = protocol_series(csv_dir)
    series = series.join(series_ranks(csv_dir), on=PARTICIPANT_SERIES)
    series = series.join(acquisition_details(csv_dir), on=PARTICIPANT_SERIES)
    series = add_study_information(series, csv_dir)
    series["serial"] = used_in_serial_comparison(series, csv_dir)
    classify_sequences(series)
    series = order_acquisitions(series)
    add_study_counts(series)
    series["PASS_balanced"] = (~balanced_failures(series)).astype(int)
    series["series_id"] = series["LONIUID"].str.removeprefix("S").astype(int)
    series = series.rename(
        columns={
            "RID": "rid",
            "LONISID": "study_id",
            "FLDSTRENG": "MagneticFieldStrength",
        }
    )
    keys = ["rid", "study_id", "series_id", "MagneticFieldStrength"]
    return series.set_index(keys)[["PASS_balanced", "rank", "seconds"]]
