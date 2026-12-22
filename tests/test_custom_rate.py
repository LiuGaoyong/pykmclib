"""Python side rate calculators, driven from C++ through pybind11 trampolines.

This exercises the feature that only works when the binding layer dispatches
virtual calls from C++ back into Python (one call per rate evaluation).
"""

from __future__ import annotations

import numpy as np
import pytest

from pykmclib import (
    KMCConfiguration,
    KMCControlParameters,
    KMCInteractions,
    KMCLattice,
    KMCLatticeModel,
    KMCProcess,
    KMCRateCalculatorPlugin,
    KMCUnitCell,
)


class DoubleRateCalculator(KMCRateCalculatorPlugin):
    """Doubles every rate and counts how often C++ called back."""

    def initialize(self):
        self.calls = 0

    def rate(
        self,
        coords,
        types_before,
        types_after,
        rate_constant,
        process_number,
        global_coordinate,
    ):
        assert coords.shape[1] == 3
        assert isinstance(types_before, (list, tuple))
        self.calls += 1
        return 2.0 * rate_constant

    def cutoff(self):
        return 1.0

    def cacheRates(self):
        return False

    def excludeFromCaching(self):
        return []


def build_model(rate_calculator=None):
    unit_cell = KMCUnitCell(
        cell_vectors=np.eye(3), basis_points=[[0.0, 0.0, 0.0]]
    )
    lattice = KMCLattice(
        unit_cell=unit_cell, repetitions=(4, 4, 1), periodic=(True, True, False)
    )
    configuration = KMCConfiguration(
        lattice=lattice, types=["B"] * 16, possible_types=["A", "B"]
    )
    coordinates = [[0.0, 0.0, 0.0]]
    processes = [
        KMCProcess(
            coordinates, ["A"], ["B"], basis_sites=[0], rate_constant=2.0
        ),
        KMCProcess(
            coordinates, ["B"], ["A"], basis_sites=[0], rate_constant=1.0
        ),
    ]
    interactions = KMCInteractions(processes=processes, implicit_wildcards=True)
    if rate_calculator is not None:
        interactions.setRateCalculator(rate_calculator=rate_calculator)
    return KMCLatticeModel(
        configuration=configuration, interactions=interactions
    )


def run(model, steps=200, seed=99):
    model.run(
        control_parameters=KMCControlParameters(
            number_of_steps=steps, dump_interval=steps, seed=seed
        ),
        quiet=True,
    )
    return model.simulation_time


def test_python_rate_calculator_is_called_from_cpp():
    model = build_model(rate_calculator=DoubleRateCalculator)
    model.run(
        control_parameters=KMCControlParameters(
            number_of_steps=20, dump_interval=20, seed=7
        )
    )

    calculator = model._backend().interactions().rateCalculator()
    assert isinstance(calculator, DoubleRateCalculator)
    assert calculator.calls > 0


def test_custom_rates_are_used_by_the_backend():
    model = build_model(rate_calculator=DoubleRateCalculator)
    assert model._backend().interactions().useCustomRates() is True

    plain = build_model()
    assert plain._backend().interactions().useCustomRates() is False


def test_doubling_the_rates_halves_the_simulation_time():
    plain_time = run(build_model(), steps=200, seed=2013)
    doubled_time = run(
        build_model(rate_calculator=DoubleRateCalculator), steps=200, seed=2013
    )

    ratio = doubled_time / plain_time
    assert abs(ratio - 0.5) < 0.05, ratio


@pytest.mark.parametrize("cache_rates", [True, False])
@pytest.mark.parametrize("cutoff", [1.5, 5.0])
def test_cutoff_covering_entire_match_list_does_not_overread(
    cache_rates, cutoff
):
    """Regression test for upstream hash.cpp/matcher.cpp end()-dereference UB.

    When cutoff >= max distance in config_match_list (e.g. cutoff=1.5 on a 2D
    lattice where range=int(1.5)=1 has max distance sqrt(2) < 1.5), upstream's
    `(*it1).distance <= cutoff && it1 != end()` dereferenced `end()`.
    """

    class FullShellCalculator(KMCRateCalculatorPlugin):
        def rate(
            self,
            coords,
            types_before,
            types_after,
            rate_constant,
            process_number,
            global_coordinate,
        ):
            return float(rate_constant)

        def cutoff(self):
            return cutoff

        def cacheRates(self):
            return cache_rates

    unit_cell = KMCUnitCell(
        cell_vectors=np.eye(3), basis_points=[[0.0, 0.0, 0.0]]
    )
    lattice = KMCLattice(
        unit_cell=unit_cell,
        repetitions=(3, 3, 1),
        periodic=(True, True, False),
    )
    config = KMCConfiguration.from_uniform(
        lattice, "B", overrides={0: "A"}, possible_types=["A", "B"]
    )
    interactions = KMCInteractions(
        processes=[
            KMCProcess.site_reaction("A", "B", rate_constant=1.0),
            KMCProcess.site_reaction("B", "A", rate_constant=1.0),
        ],
        rate_calculator=FullShellCalculator,
    )
    model = KMCLatticeModel(config, interactions)
    model.run(steps=20, dump_interval=20, seed=13, quiet=True)
    assert model.steps_executed == 20


@pytest.mark.parametrize("bad_rate", [-1.0, float("nan"), float("inf")])
def test_invalid_custom_rate_raises_value_error(bad_rate):
    """Negative, NaN, or infinite custom rates must fail cleanly in C++."""

    class BadRate(KMCRateCalculatorPlugin):
        def rate(
            self,
            coords,
            types_before,
            types_after,
            rate_constant,
            process_number,
            global_coordinate,
        ):
            return bad_rate

    model = build_model(rate_calculator=BadRate)
    with pytest.raises(ValueError, match="finite and non-negative"):
        model.run(steps=5, dump_interval=5, seed=1, quiet=True)


def test_custom_backend_rate_callback_override_matches_direct_rate_path():
    """Subclasses overriding backendRateCallback remain fully supported."""

    class OverrideCallbackCalc(DoubleRateCalculator):
        def backendRateCallback(
            self,
            cpp_coords,
            coords_len,
            types_before,
            types_after,
            rate_constant,
            process_number,
            global_x,
            global_y,
            global_z,
        ):
            return super().backendRateCallback(
                cpp_coords,
                coords_len,
                types_before,
                types_after,
                rate_constant,
                process_number,
                global_x,
                global_y,
                global_z,
            )

    t_direct = run(
        build_model(rate_calculator=DoubleRateCalculator), steps=100, seed=19
    )
    t_override = run(
        build_model(rate_calculator=OverrideCallbackCalc), steps=100, seed=19
    )
    assert t_direct == t_override

    # Instance-level backendRateCallback override in initialize() is also respected.
    calls = 0

    class InstanceOverrideCalc(DoubleRateCalculator):
        def initialize(self):
            super().initialize()
            orig = self.backendRateCallback

            def _hook(*args):
                nonlocal calls
                calls += 1
                return orig(*args)

            self.backendRateCallback = _hook  # type: ignore[method-assign]

    t_inst = run(
        build_model(rate_calculator=InstanceOverrideCalc), steps=50, seed=19
    )
    assert calls > 0
    assert t_inst > 0.0
