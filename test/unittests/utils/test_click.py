import click
import pytest
from click.testing import CliRunner

from clinica.utils.click import EnumChoice
from clinica.utils.pet import SUVRReferenceRegion, Tracer


@pytest.mark.parametrize("member", [Tracer.FDG, SUVRReferenceRegion.CEREBELLUM_PONS2])
def test_enum_choice_accepts_values(member):
    @click.command()
    @click.argument("x", type=EnumChoice(type(member)))
    @click.option("--default", type=EnumChoice(type(member)), default=member)
    def cli(x, default):
        assert x is member and default is member

    result = CliRunner().invoke(cli, [member.value])

    assert result.exit_code == 0, result.output
