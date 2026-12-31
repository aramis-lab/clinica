"""Click parameter types shared by Clinica commands."""

from enum import Enum

import click


class EnumChoice(click.Choice):
    """Choice over an enumeration which accepts the values of its members.

    Since click 8.2, ``click.Choice`` accepts the names of the members instead.
    """

    def normalize_choice(self, choice, ctx):
        if isinstance(choice, Enum):
            choice = choice.value
        return super().normalize_choice(choice, ctx)
