from importlib import import_module
from pathlib import Path
from typing import Optional
from unittest.mock import patch

import pytest
from click.testing import CliRunner

from clinica.iotools.cli import (
    center_nifti,
    check_missing_modalities,
    check_missing_processing,
    describe,
)

# The package `clinica.iotools` exposes the function `center_nifti`, which hides
# the module of the same name: the module has to be imported explicitly to patch
# the function where the client looks it up.
center_nifti_module = import_module("clinica.iotools.center_nifti")


@patch("clinica.iotools.data_handling.compute_missing_processing")
def test_check_missing_processing(mock_compute_missing_processing, tmp_path):
    (tmp_path / "bids").mkdir()
    (tmp_path / "caps").mkdir()
    runner = CliRunner()
    result = runner.invoke(
        check_missing_processing,
        [
            str(tmp_path / "bids"),
            str(tmp_path / "caps"),
            str(tmp_path / "outfile"),
        ],
    )
    assert result.exit_code == 0
    mock_compute_missing_processing.assert_called_once_with(
        str(tmp_path / "bids"),
        str(tmp_path / "caps"),
        str(tmp_path / "outfile"),
    )


@pytest.fixture
def input_argument_list(
    tmp_path: Path, option_name: Optional[str], option_value: Optional[str]
) -> list:
    input_argument_list = [
        str(tmp_path / "bids"),
        str(tmp_path / "output"),
    ]
    if option_name:
        input_argument_list.extend([option_name, option_value])
    return input_argument_list


@pytest.fixture
def expected_arguments_passed_to_mock(
    tmp_path: Path, option_name: Optional[str], option_value: Optional[str]
) -> list:
    expected_arguments_passed_to_mock = [
        str(tmp_path / "bids"),
        str(tmp_path / "output"),
    ]
    if option_name:
        expected_arguments_passed_to_mock.append(option_value)
    else:
        expected_arguments_passed_to_mock.append("missing_mods")
    return expected_arguments_passed_to_mock


@pytest.mark.parametrize(
    "option_name,option_value",
    [
        (None, None),
        ("--output_prefix", "foobar"),
        ("--output_prefix", ""),
    ],
)
@patch("clinica.iotools.data_handling.compute_missing_mods")
def test_check_missing_modalities(
    mock_compute_missing_mods,
    tmp_path,
    option_name,
    option_value,
    input_argument_list,
    expected_arguments_passed_to_mock,
):
    (tmp_path / "bids").mkdir()
    runner = CliRunner()
    result = runner.invoke(check_missing_modalities, input_argument_list)
    assert result.exit_code == 0
    mock_compute_missing_mods.assert_called_once_with(
        *expected_arguments_passed_to_mock
    )


@patch("clinica.iotools.describe.describe")
def test_describe(mock_describe, tmp_path):
    runner = CliRunner()
    result = runner.invoke(describe, [str(tmp_path / "dataset")])
    assert result.exit_code == 0
    mock_describe.assert_called_once_with(str(tmp_path / "dataset"))


@pytest.mark.parametrize(
    "options,expected_modalities,expected_threshold",
    [
        ([], ("T1w",), 50),
        (["-m", "FLAIR"], ("FLAIR",), 50),
        (["--modality", "FLAIR"], ("FLAIR",), 50),
        (["-m", "T1w", "-m", "pet", "-m", "dwi"], ("T1w", "pet", "dwi"), 50),
        (["-t", "0"], ("T1w",), 0),
        (["--threshold", "80"], ("T1w",), 80),
        (["-m", "FLAIR", "-t", "10"], ("FLAIR",), 10),
    ],
)
@patch.object(center_nifti_module, "center_nifti")
def test_center_nifti(
    mock_center_nifti, tmp_path, options, expected_modalities, expected_threshold
):
    (tmp_path / "bids").mkdir()
    runner = CliRunner()
    result = runner.invoke(
        center_nifti, [str(tmp_path / "bids"), str(tmp_path / "output")] + options
    )
    assert result.exit_code == 0
    mock_center_nifti.assert_called_once_with(
        str(tmp_path / "bids"),
        str(tmp_path / "output"),
        modalities=expected_modalities,
        centering_threshold=expected_threshold,
    )


@patch.object(center_nifti_module, "center_nifti")
def test_center_nifti_threshold_should_be_an_integer(mock_center_nifti, tmp_path):
    (tmp_path / "bids").mkdir()
    runner = CliRunner()
    result = runner.invoke(
        center_nifti,
        [str(tmp_path / "bids"), str(tmp_path / "output"), "-t", "foo"],
    )
    assert result.exit_code == 2
    assert "Invalid value for '-t' / '--threshold'" in result.output
    mock_center_nifti.assert_not_called()


@patch.object(center_nifti_module, "center_nifti")
def test_center_nifti_bids_directory_should_exist(mock_center_nifti, tmp_path):
    runner = CliRunner()
    result = runner.invoke(
        center_nifti, [str(tmp_path / "bids"), str(tmp_path / "output")]
    )
    assert result.exit_code == 2
    assert "Invalid value for 'BIDS_DIRECTORY'" in result.output
    mock_center_nifti.assert_not_called()


@patch.object(center_nifti_module, "center_nifti")
def test_center_nifti_overwrite_existing_dataset(mock_center_nifti, tmp_path):
    from clinica.utils.exceptions import ClinicaExistingDatasetError

    (tmp_path / "bids").mkdir()
    mock_center_nifti.side_effect = [
        ClinicaExistingDatasetError(tmp_path / "output"),
        None,
    ]
    runner = CliRunner()
    result = runner.invoke(
        center_nifti,
        [str(tmp_path / "bids"), str(tmp_path / "output"), "-m", "FLAIR", "-t", "10"],
        input="y\n",
    )
    assert result.exit_code == 0
    assert "Target BIDS directory is not empty" in result.output
    assert mock_center_nifti.call_count == 2
    mock_center_nifti.assert_called_with(
        str(tmp_path / "bids"),
        str(tmp_path / "output"),
        modalities=("FLAIR",),
        centering_threshold=10,
        overwrite_existing_files=True,
    )


@patch.object(center_nifti_module, "center_nifti")
def test_center_nifti_do_not_overwrite_existing_dataset(mock_center_nifti, tmp_path):
    from clinica.utils.exceptions import ClinicaExistingDatasetError

    (tmp_path / "bids").mkdir()
    mock_center_nifti.side_effect = ClinicaExistingDatasetError(tmp_path / "output")
    runner = CliRunner()
    result = runner.invoke(
        center_nifti,
        [str(tmp_path / "bids"), str(tmp_path / "output")],
        input="n\n",
    )
    assert result.exit_code == 0
    assert "Clinica will now exit..." in result.output
    mock_center_nifti.assert_called_once_with(
        str(tmp_path / "bids"),
        str(tmp_path / "output"),
        modalities=("T1w",),
        centering_threshold=50,
    )
