"""Packaging checks: the calibrated parameter file must be a package resource.

The calibration file changes scoring behaviour, so a build that omits it
silently reverts to the uncalibrated defaults. These tests pass under an
editable install AND under a wheel install (the CI `package` job runs the
same assertions against the installed wheel from outside the source tree).
"""

import importlib.resources
import json

from alienist import global_functions as gf


def test_calibration_file_is_importable_resource():
    res = importlib.resources.files('alienist').joinpath('_calibration.json')
    assert res.is_file(), '_calibration.json is not reachable as a package resource'
    data = json.loads(res.read_text())
    assert 'region_composition_only_cap' in data


def test_loaded_stat_params_reflect_committed_calibration():
    # The calibrated values differ from the code defaults; if the resource
    # were missing, STAT_PARAMS would silently hold the defaults instead.
    res = importlib.resources.files('alienist').joinpath('_calibration.json')
    data = json.loads(res.read_text())
    for key in data:
        if key.startswith('_'):
            continue
        assert gf.STAT_PARAMS[key] == data[key], (
            f'STAT_PARAMS[{key!r}] does not match the committed calibration'
        )
