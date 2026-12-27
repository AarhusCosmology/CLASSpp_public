"""The scenario list of scenarios.py is complete and does what it says. Needs no build of CLASS."""
import itertools
import pathlib
import re

import scenarios
from scenarios import COMBINATIONS, COVERING, MODELS


def test_every_species_has_a_scenario():
    """Each kTypeName of species/ belongs to a model. A new species needs an entry in MODELS."""
    headers = (pathlib.Path(__file__).resolve().parent.parent / 'species').glob('*.h')
    types = {name for header in headers for name in re.findall(r'kTypeName\s*=\s*"(\w+)"', header.read_text())}
    assert len(types) > 20, 'the species/ headers were not found, or they name their types differently now'
    covered = set(scenarios.LCDM_SPECIES).union(*(model.species for model in MODELS.values()))
    assert covered == types


def test_every_model_is_in_the_pull_request_and_the_memory_check():
    for runs in (scenarios.scenarios(2), scenarios.memory_check_scenarios(3)):
        for name in [*MODELS, *COMBINATIONS]:
            assert any(run.startswith(name + '_') for run in runs), name


def test_levels_are_nested():
    levels = [scenarios.scenarios(level) for level in range(4)]
    for lower, higher in itertools.pairwise(levels):
        assert lower.items() <= higher.items()


def test_covering_has_every_pair_of_choices():
    def pairs(settings):
        return {pair for setting in settings
                for pair in itertools.combinations(sorted(setting.items()), 2)}

    allowed = [setting for setting in scenarios.product(scenarios.OUTPUTS, scenarios.NONLINEAR, scenarios.LENSING,
                                                       scenarios.MODES)
               if not scenarios.is_incompatible(setting)]
    assert pairs(COVERING) == pairs(allowed)
    assert len(COVERING) < len(allowed) / 2


def test_combinations_do_not_disagree():
    """combine() drops what cannot be combined; a listed combination must not vanish that way."""
    for name, models in COMBINATIONS.items():
        assert scenarios.combine(models, scenarios.KEY_SETTINGS['lensed']) is not None, name


def test_carousel_repeats_with_its_seed():
    assert scenarios.carousel('20261227-1') == scenarios.carousel('20261227-1')
    assert scenarios.carousel('20261227-1') != scenarios.carousel('20261227-2')
