import os
from pathlib import Path
from unittest import mock

import pytest

from clinica.utils.exceptions import ClinicaCAPSError


def _padding_to_3(number: int) -> str:
    number_string = str(number)
    return "0" * (3 - len(number_string)) + number_string


def _running_mris_expand_with_subprocess_mock(command_name: str, command: str):
    cmd_parts = command.split(" ")
    # cmd line contains : number of files to write -1 (-4), base file name (-1)
    for n in range(0, int(cmd_parts[-4]) + 1):
        (Path(os.getcwd()) / (cmd_parts[-1] + _padding_to_3(n))).touch()


@pytest.mark.parametrize("_platform_system_mock", [lambda: "darwin", lambda: "linux"])
def test_build_mris_expand_cmd(tmp_path, _platform_system_mock):
    from clinica.pipelines.pet.surface.utils import _build_mris_expand_cmd

    in_surface = tmp_path / "lh.white"

    with mock.patch(
        "clinica.pipelines.pet.surface.utils.platform.system",
        wraps=_platform_system_mock,
    ) as mocked:
        result = _build_mris_expand_cmd(in_surface)
        assert f"mris_expand -thickness -N 13 {in_surface} 0.65 lh.white_exp-" in result
        if _platform_system_mock().startswith("darwin"):
            assert "export" in result


def test_mris_expand(tmp_path):
    from clinica.pipelines.pet.surface.utils import run_mris_expand

    name = "lh.white"
    in_surface = tmp_path / name
    in_surface.touch()

    with mock.patch(
        "clinica.pipelines.pet.surface.utils.run_command_as_subprocess",
        wraps=_running_mris_expand_with_subprocess_mock,
    ) as mocked:
        run_mris_expand(in_surface)
        mocked.assert_called_once()

    outputs = list(Path(os.getcwd()).glob(rf"*{name}*"))
    assert len(outputs) == 7
    assert {_padding_to_3(x) for x in range(7, 14)} == set(
        map(lambda x: x.name.split("-")[-1], outputs)
    )


def test_merge_nifti_volumes(tmp_path):
    import nibabel as nib
    import numpy as np

    from clinica.pipelines.pet.surface.utils import merge_nifti_volumes

    image1 = nib.Nifti1Image(np.random.rand(3, 3, 3, 1), affine=np.eye(4))
    image2 = nib.Nifti1Image(np.random.rand(3, 3, 3, 1), affine=np.eye(4))
    nib.save(image1, tmp_path / "1.nii.gz")
    nib.save(image2, tmp_path / "2.nii.gz")

    merged_file_path = merge_nifti_volumes(
        [str(tmp_path / "1.nii.gz"), str(tmp_path / "2.nii.gz")]
    )
    merged_image = nib.load(merged_file_path)
    assert merged_image.shape == (3, 3, 3, 2)


def test_get_longitudinal_folder_name_found(tmp_path):
    from clinica.pipelines.pet.surface.utils import _get_longitudinal_folder_name

    (tmp_path / "long-foo").mkdir()

    assert _get_longitudinal_folder_name(tmp_path) == "long-foo"


def test_get_longitudinal_folder_name_not_found(tmp_path):
    from clinica.pipelines.pet.surface.utils import _get_longitudinal_folder_name

    with pytest.raises(ClinicaCAPSError, match=f"does not contain a folder"):
        _get_longitudinal_folder_name(tmp_path)


def test_get_longitudinal_folder_name_too_many(tmp_path):
    from clinica.pipelines.pet.surface.utils import _get_longitudinal_folder_name

    (tmp_path / "long-foo").mkdir()
    (tmp_path / "long-bar").mkdir()

    with pytest.raises(ClinicaCAPSError, match=f"2 folders"):
        _get_longitudinal_folder_name(tmp_path)


def test_get_output_dir(tmp_path, mocker):
    from clinica.pipelines.pet.surface.utils import get_output_dir

    assert (
        get_output_dir(False, tmp_path, "sub-foo", "ses-bar")
        == tmp_path / "subjects" / "sub-foo" / "ses-bar" / "pet" / "surface"
    )
    mocker.patch(
        "clinica.pipelines.pet.surface.utils._get_longitudinal_folder_name",
        return_value="long-foobar",
    )
    assert (
        get_output_dir(True, tmp_path, "sub-foo", "ses-bar")
        == tmp_path
        / "subjects"
        / "sub-foo"
        / "ses-bar"
        / "pet"
        / "long-foobar"
        / "surface_longitudinal"
    )


def test_get_new_subjects_dir(tmp_path, mocker):
    from clinica.pipelines.pet.surface.utils import _get_new_subjects_dir

    assert _get_new_subjects_dir(False, tmp_path, "sub-foo", "ses-bar") == (
        tmp_path
        / "subjects"
        / "sub-foo"
        / "ses-bar"
        / "t1"
        / "freesurfer_cross_sectional",
        "sub-foo_ses-bar",
    )
    mocker.patch(
        "clinica.pipelines.pet.surface.utils._get_longitudinal_folder_name",
        return_value="long-foobar",
    )
    assert _get_new_subjects_dir(True, tmp_path, "sub-foo", "ses-bar") == (
        tmp_path
        / "subjects"
        / "sub-foo"
        / "ses-bar"
        / "t1"
        / "long-foobar"
        / "freesurfer_longitudinal",
        "sub-foo_ses-bar.long.sub-foo_long-foobar",
    )


def _run_gtmseg_mock(freesurfer_id: str, subjects_dir: Path):
    mri_folder = subjects_dir / freesurfer_id / "mri"
    mri_folder.mkdir(parents=True)
    for file_name in ("gtmseg.mgz", "gtmseg.ctab", "gtmseg.lta"):
        (mri_folder / file_name).touch()


def test_perform_gtmseg(tmp_path):
    from unittest.mock import patch

    from clinica.pipelines.pet.surface.utils import perform_gtmseg

    with patch(
        "clinica.pipelines.pet.surface.utils._run_gtmseg",
        wraps=_run_gtmseg_mock,
    ) as gtmseg_mock:
        with patch(
            "clinica.pipelines.pet.surface.utils._get_new_subjects_dir",
            return_value=(tmp_path / "sub_foo", "sub_foo_long"),
        ) as dir_mock:
            (tmp_path / "sub_foo").mkdir()
            perform_gtmseg(tmp_path, "sub_foo", "ses-bar", False)
            gtmseg_mock.assert_called_once()
            dir_mock.assert_called_once()


def test_remove_nan_from_image(tmp_path):
    import nibabel as nib
    import numpy as np

    from clinica.pipelines.pet.surface.utils import remove_nan_from_image
    from clinica.utils.testing_utils import build_test_image_cubic_object

    nib.save(
        build_test_image_cubic_object((5, 5, 5), 0, np.nan, 1), tmp_path / "test.nii.gz"
    )
    result = remove_nan_from_image(tmp_path / "test.nii.gz")
    assert not (np.isnan(nib.load(result).get_fdata())).any()
