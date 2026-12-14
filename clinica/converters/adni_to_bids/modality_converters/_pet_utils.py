from enum import Enum

import pandas as pd

from clinica.converters.adni_to_bids._modality import (
    ADNIPETPreprocessingStep,
)
from clinica.utils.stream import cprint

from .._utils import load_all_images_metadata

__all__ = [
    "load_all_images_metadata",
    "get_images_pet",
    "ADNITracer",
    "define_pet_processing_step_with_tracer",
]


class ADNITracer(str, Enum):
    AV45 = "AV45"
    FBB = "FBB"
    PIB = "PIB"
    FDG = "FDG"
    AV1451 = "AV1451"


def define_pet_processing_step_with_tracer(
    tracer: ADNITracer, step: ADNIPETPreprocessingStep
) -> str:
    if step == ADNIPETPreprocessingStep.STEP0:
        return f"{step.value} {tracer.value}"
    if tracer == ADNITracer.FDG:
        return step.value
    return f"{tracer.value} {step.value}"


def get_images_pet(
    subject: str,
    pet_qc_subj: pd.DataFrame,
    subject_pet_meta: pd.DataFrame,
    df_cols: list[str],
    modality: str,
    sequences_preprocessing_step: list[str],
    viscode_field: str = "VISCODE2",
) -> list[pd.DataFrame]:
    """Selection of scans passing QC and at the chosen preprocessing stage is performed.

    Args:
        subject: Subject identifier
        pet_qc_subj: Dataframe containing QC for scans for the subject
        subject_pet_meta: Dataframe containing metadata for scans for the subject
        df_cols: Columns of output dataframe
        modality: Imaging modality
        sequences_preprocessing_step: List of sequence names that correspond to desired preprocessing stage
        viscode_field: Name of the field in the pet_qc_subj dataframe that provides to the visit code

    Returns: Dataframe containing images metadata
    """
    from clinica.utils.filemanip import replace_special_characters_with_symbol
    from clinica.utils.pet import Tracer

    subj_dfs_list = []
    for visit in list(pet_qc_subj[viscode_field].unique()):
        if pd.isna(visit):
            continue
        pet_qc_visit = pet_qc_subj[pet_qc_subj[viscode_field] == visit]
        if pet_qc_visit.empty:
            continue
        # If there are several scans for a timepoint we start with image acquired last (higher LONIUID)
        pet_qc_visit = pet_qc_visit.sort_values("LONIUID", ascending=False)

        original_pet_meta = pd.DataFrame(columns=subject_pet_meta.columns)
        qc_visit = pet_qc_visit.iloc[0]
        for qc_index in range(len(pet_qc_visit)):
            qc_visit = pet_qc_visit.iloc[qc_index]

            # We are looking for FDG PET metadata of Original images, that passed QC,
            # acquired at the same date as the current scan that passed QC for the current visit,
            # not containing ‘early’ in the sequence name

            original_pet_meta = subject_pet_meta[
                (subject_pet_meta["image_type"] == "Original")
                & (subject_pet_meta["image_id"] == int(qc_visit.LONIUID[1:]))
                & (subject_pet_meta["image_date"] == qc_visit.EXAMDATE)
                & ~subject_pet_meta.image_description.str.contains(
                    "early", case=False, na=False
                )
            ]
            # Check if we found a matching image. If yes, we stop looking for it.
            if not original_pet_meta.empty:
                break

        if original_pet_meta.empty:
            cprint(
                f"No {modality} images metadata for subject {subject} and visit {qc_visit[viscode_field]}",
                lvl="info",
            )
            continue

        original_image = original_pet_meta.iloc[0]

        # Find the requested preprocessing stage within the QC-selected series.
        averaged_pet_meta = subject_pet_meta[
            subject_pet_meta["image_description"].isin(sequences_preprocessing_step)
            & (subject_pet_meta["series_id"] == original_image["series_id"])
        ]

        raw_requested = bool(sequences_preprocessing_step) and all(
            name.startswith(ADNIPETPreprocessingStep.STEP0.value)
            for name in sequences_preprocessing_step
        )

        if raw_requested:
            sel_image = original_image
            original = True
        elif averaged_pet_meta.empty:
            cprint(
                f"No matching PET preprocessing stage in clinical metadata for "
                f"{subject}, visit {visit}, series {original_image['series_id']}. "
                f"Requested: {', '.join(sequences_preprocessing_step)}. Skipping conversion.",
                lvl="warning",
            )
            continue
        else:
            sel_image = averaged_pet_meta.iloc[0]
            original = False

        image_visit = sel_image["image_visit"]
        if pd.isna(image_visit) or not str(image_visit).strip():
            cprint(
                f"No image visit for {subject}, image {sel_image['image_id']}; skipping.",
                lvl="warning",
            )
            continue

        phase = "ADNI1" if modality == "PIB-PET" else qc_visit.Phase
        sequence = replace_special_characters_with_symbol(
            sel_image.image_description, symbol="_"
        )
        date = sel_image["image_date"]
        study_id = sel_image["study_id"]
        series_id = sel_image["series_id"]
        image_id = sel_image["image_id"]

        # If it is an amyloid PET we need to find which is the tracer of the scan and add it to the
        if modality == "Amyloid-PET":
            if "av45" in sel_image.image_description.lower():
                tracer = Tracer.AV45.value
            elif "fbb" in sel_image.image_description.lower():
                tracer = Tracer.FBB.value
            else:
                cprint(
                    msg=(
                        f"Unknown tracer for Amyloid PET image metadata for subject {subject} "
                        f"for visit {qc_visit[viscode_field]}"
                    ),
                    lvl="warning",
                )
                continue

            scan_data = [
                [
                    phase,
                    subject,
                    image_visit,
                    sequence,
                    date,
                    str(study_id),
                    str(series_id),
                    str(image_id),
                    original,
                    tracer,
                ]
            ]
        else:
            scan_data = [
                [
                    phase,
                    subject,
                    image_visit,
                    sequence,
                    date,
                    str(study_id),
                    str(series_id),
                    str(image_id),
                    original,
                ]
            ]

        row_to_append = pd.DataFrame(scan_data, columns=df_cols)
        subj_dfs_list.append(row_to_append)

    return subj_dfs_list
