from __future__ import annotations

from typing import Union

from attrs import define
from packaging.version import Version

from ._dataset_type import DatasetType

BIDS_VERSION = Version("1.7.0")


@define
class BIDSDatasetDescription:
    name: str
    generated_by: list[Union[str, Activity.id]]
    bids_version: Version = BIDS_VERSION
    dataset_type: DatasetType = DatasetType.RAW


class Activity:
    id: str  # “bids::prov#conversion-Mc7AuqhD”
    label: str  # maybe used to generated id
    description: str  # for user
    command: str
    author: str
    associated_with: list[Union[str, Software.id]]
    uses: list[Union[str, Environment.id, IO.id]]


class Software:
    id: str
    label: str
    version: Union[str, Version]
    alternative_identifier: str  # "RRID:SCR_001905"
    acted_on_behalf_of: Union[str, Software.id]  # should be optional


class Environment:
    # should be either docker or normal depending on activity author
    id: str
    label: str
    operating_system: str
    dependencies: dict


class IO:
    id: str
    label: str
    at_location: str
    is_folder: bool = True
    generated_by: list[
        Union[str, Activity.id]
    ]  # should be optional #instances should be okay but import ?
    checksum: dict  # should be optional
