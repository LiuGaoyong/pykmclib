"""Lattice KMC model class and output/clock utilities subclassing :mod:`pykmclib._core`."""

from __future__ import annotations

import contextlib
import io
import math
import os
from collections.abc import Iterator, Sequence
from pathlib import Path
from typing import Any

import numpy as np

from pykmclib._core.Analysis.OnTheFlyMSD import (
    OnTheFlyMSD as _CoreOnTheFlyMSD,
)
from pykmclib._core.CoreComponents.KMCConfiguration import (
    KMCConfiguration as _CoreKMCConfiguration,
)
from pykmclib._core.CoreComponents.KMCControlParameters import (
    KMCControlParameters as _CoreKMCControlParameters,
)
from pykmclib._core.CoreComponents.KMCInteractions import (
    KMCInteractions as _CoreKMCInteractions,
)
from pykmclib._core.CoreComponents.KMCLatticeModel import (
    KMCLatticeModel as _CoreKMCLatticeModel,
)
from pykmclib._core.PluginInterfaces.KMCAnalysisPlugin import (
    KMCAnalysisPlugin as _CoreKMCAnalysisPlugin,
)
from pykmclib._core.PluginInterfaces.KMCBreakerPlugin import (
    KMCBreakerPlugin as _CoreKMCBreakerPlugin,
)
from pykmclib._core.Utilities.CheckUtilities import checkSequenceOf
from pykmclib._core.Utilities.PrintUtilities import prettyPrint
from pykmclib._core.Utilities.Trajectory.LatticeTrajectory import (
    LatticeTrajectory,
)
from pykmclib._core.Utilities.Trajectory.XYZTrajectory import XYZTrajectory
from pykmclib.analysis.composition import TimeAveragedComposition
from pykmclib.analysis.events import EventCounter
from pykmclib.plugins.redistribution import (
    RandomRedistribution,
    RedistributionMode,
)

from .backend import Backend as _Backend
from .control import KMCControlParameters
from .exceptions import Error
from .interactions import KMCInteractions

__all__ = ["KMCLatticeModel", "simulation_time", "suppress_output"]

# Maximum chunk executed inside C++ before returning to Python so signals
# (such as KeyboardInterrupt) stay responsive on very long runs.
_MAX_CPP_CHUNK = 10_000


@contextlib.contextmanager
def suppress_output() -> Iterator[None]:
    """Silence ``KMCLib:`` progress banners written to ``sys.stdout``."""
    with contextlib.redirect_stdout(io.StringIO()):
        yield


def simulation_time(model: _CoreKMCLatticeModel) -> float:
    """Return the current simulation clock of ``model`` (``0.0`` before running).

    Works on both :class:`pykmclib.core.KMCLatticeModel` and raw
    :class:`pykmclib._core.CoreComponents.KMCLatticeModel.KMCLatticeModel`
    instances without requiring callers to touch private name-mangled attributes.
    """
    timer = getattr(model, "_KMCLatticeModel__cpp_timer", None)
    if timer is None:
        return 0.0
    return float(timer.simulationTime())


class KMCLatticeModel(_CoreKMCLatticeModel):
    """Central lattice kinetic Monte Carlo simulation driver.

    Subclasses
    :class:`pykmclib._core.CoreComponents.KMCLatticeModel.KMCLatticeModel`,
    adding :attr:`simulation_time`, :attr:`steps_executed`,
    :attr:`available_sites`, :attr:`total_rate`, :attr:`configuration`,
    :attr:`interactions`, interactive :meth:`step`, C++ chunked stepping in
    :meth:`run` (bit-for-bit identical to :mod:`pykmclib._core`), shorthand
    ``run(steps=..., seed=...)`` parameters, ``quiet=True`` execution,
    :class:`pathlib.Path` trajectory support, and empty-list tolerance for
    ``analysis`` / ``breakers``.
    """

    def __init__(
        self,
        configuration: _CoreKMCConfiguration | None = None,
        interactions: _CoreKMCInteractions | None = None,
        *,
        redistribution: RandomRedistribution | None = None,
    ) -> None:
        if redistribution is not None and not isinstance(
            redistribution, RandomRedistribution
        ):
            raise TypeError(
                "'redistribution' must be a RandomRedistribution instance or None"
            )
        super().__init__(
            configuration=configuration,
            interactions=interactions,
        )
        self._configuration = configuration
        self._interactions = interactions
        self._redistribution = redistribution
        self._redist_seeded = False
        self._steps_executed = 0

    def _build_fresh_interactions_backend(self, cpp_lattice_map: Any) -> Any:
        """Create a dedicated C++ ``Interactions`` backend for this model."""
        if self._configuration is None or self._interactions is None:
            raise Error(
                "Model configuration or interactions is not initialized."
            )
        inter = self._interactions
        if isinstance(inter, KMCInteractions):
            return inter._backend(
                self._configuration.possibleTypes(),
                cpp_lattice_map.nBasis(),
                self._configuration,
            )
        # Upstream _CoreKMCInteractions caches a single C++ Interactions object;
        # reset the cache transiently so each model (or redistribution upgrade)
        # owns an independent C++ Interactions instance.
        prev_backend = getattr(inter, "_KMCInteractions__backend", None)
        prev_rc = getattr(inter, "_KMCInteractions__rate_calculator", None)
        setattr(inter, "_KMCInteractions__backend", None)  # noqa: B010
        try:
            return inter._backend(
                self._configuration.possibleTypes(),
                cpp_lattice_map.nBasis(),
                self._configuration,
            )
        except Exception:
            setattr(  # noqa: B010
                inter, "_KMCInteractions__backend", prev_backend
            )
            setattr(  # noqa: B010
                inter, "_KMCInteractions__rate_calculator", prev_rc
            )
            raise

    def _ensure_redistribution_backend(self) -> Any:
        """Return a C++ ``RedistributingLatticeModel``, upgrading lazily if needed."""
        existing = getattr(self, "_KMCLatticeModel__backend", None)
        if isinstance(existing, _Backend.RedistributingLatticeModel):
            return existing
        if self._configuration is None or self._interactions is None:
            raise Error(
                "Model configuration or interactions is not initialized."
            )
        cpp_config = self._configuration._backend()
        cpp_lattice_map = self._configuration._latticeMap()
        cpp_interactions = self._build_fresh_interactions_backend(
            cpp_lattice_map
        )
        cpp_timer = getattr(self, "_KMCLatticeModel__cpp_timer", None)
        if cpp_timer is None:
            cpp_timer = _Backend.SimulationTimer()
            setattr(self, "_KMCLatticeModel__cpp_timer", cpp_timer)  # noqa: B010
        # Drop any existing LatticeModel before creating RedistributingLatticeModel
        # so only one engine holds matching tables for cpp_interactions.
        setattr(self, "_KMCLatticeModel__backend", None)  # noqa: B010
        cpp_model = _Backend.RedistributingLatticeModel(
            cpp_config,
            cpp_timer,
            cpp_lattice_map,
            cpp_interactions,
        )
        setattr(self, "_KMCLatticeModel__backend", cpp_model)  # noqa: B010
        return cpp_model

    def _backend(self) -> Any:
        existing = getattr(self, "_KMCLatticeModel__backend", None)
        if existing is not None:
            return existing
        if self._redistribution is not None:
            return self._ensure_redistribution_backend()
        if self._configuration is None or self._interactions is None:
            raise Error(
                "Model configuration or interactions is not initialized."
            )
        cpp_config = self._configuration._backend()
        cpp_lattice_map = self._configuration._latticeMap()
        cpp_interactions = self._build_fresh_interactions_backend(
            cpp_lattice_map
        )
        cpp_timer = _Backend.SimulationTimer()
        setattr(self, "_KMCLatticeModel__cpp_timer", cpp_timer)  # noqa: B010
        cpp_model = _Backend.LatticeModel(
            cpp_config,
            cpp_timer,
            cpp_lattice_map,
            cpp_interactions,
        )
        setattr(self, "_KMCLatticeModel__backend", cpp_model)  # noqa: B010
        return cpp_model

    @property
    def redistribution(self) -> RandomRedistribution | None:
        """Default post-step :class:`RandomRedistribution` policy, if configured."""
        return self._redistribution

    @property
    def simulation_time(self) -> float:
        """Current simulation time of the C++ timer (``0.0`` before running)."""
        return simulation_time(self)

    @property
    def steps_executed(self) -> int:
        """Total number of KMC steps executed by this model instance."""
        return self._steps_executed

    @property
    def available_sites(self) -> int:
        """Current number of available process sites in the C++ backend."""
        return int(self._backend().interactions().totalAvailableSites())

    @property
    def total_rate(self) -> float:
        """Current total escape rate ``R_tot`` (``0.0`` if no process is available)."""
        cpp_interactions = self._backend().interactions()
        if cpp_interactions.totalAvailableSites() == 0:
            return 0.0
        return float(cpp_interactions.totalRate())

    @property
    def configuration(self) -> Any:
        """The :class:`KMCConfiguration` bound to this model."""
        return self._configuration

    @property
    def interactions(self) -> Any:
        """The :class:`KMCInteractions` bound to this model."""
        return self._interactions

    def redistribute(
        self,
        fraction: float = 0.05,
        *,
        mode: RedistributionMode = "auto",
        empty_species: str | Sequence[str] | None = None,
        species: Sequence[str] | None = None,
        basis_sites: Sequence[int] | None = None,
        seed: int | None = None,
    ) -> int:
        """Execute one in-place C++ incremental random redistribution step.

        Species counts within every basis sublattice are strictly conserved,
        ``latestEventProcess()`` and ``latestEventSite()`` are preserved, and
        only neighborhoods of mutated sites are re-matched.

        :returns: Number of lattice sites whose occupancy actually changed.
        """
        policy = RandomRedistribution(
            fraction=fraction,
            interval=1,
            mode=mode,
            empty_species=empty_species,
            species=species,
            basis_sites=basis_sites,
            seed=seed,
        )
        cpp_model = self._ensure_redistribution_backend()
        (
            _,
            r_fraction,
            r_mode,
            r_empty,
            r_allowed,
            r_basis,
            r_seed64,
        ) = policy.resolve_for_backend(
            self._configuration,
            int(cpp_model.latticeMap().nBasis()),
            fallback_seed=0,
        )
        if seed is not None:
            cpp_model.seedRedistribution(r_seed64)
            self._redist_seeded = True
        return int(
            cpp_model.redistribute(
                r_fraction, r_mode, r_empty, r_allowed, r_basis
            )
        )

    def step(self, n: int = 1) -> float:
        """Advance the simulation by ``n`` elementary KMC steps.

        :param n: Non-negative number of steps to execute.
        :returns: Updated :attr:`simulation_time`.
        """
        if isinstance(n, bool) or not isinstance(n, (int, np.integer)):
            raise TypeError("step count 'n' must be a non-negative integer")
        count = int(n)
        if count < 0:
            raise ValueError("step count 'n' must be non-negative")
        redist = self._redistribution
        r_interval = 1
        r_fraction = 0.05
        r_mode = 0
        r_empty: list[int] = []
        r_allowed: list[int] = []
        r_basis: list[int] = []
        if redist is not None:
            cpp_model = self._ensure_redistribution_backend()
            (
                r_interval,
                r_fraction,
                r_mode,
                r_empty,
                r_allowed,
                r_basis,
                r_seed64,
            ) = redist.resolve_for_backend(
                self._configuration,
                int(cpp_model.latticeMap().nBasis()),
                fallback_seed=0,
            )
            if not self._redist_seeded:
                cpp_model.seedRedistribution(r_seed64)
                self._redist_seeded = True
        else:
            cpp_model = self._backend()
        if count == 0:
            return self.simulation_time
        remaining = count
        while remaining > 0:
            chunk = min(remaining, _MAX_CPP_CHUNK)
            if redist is not None:
                done = int(
                    cpp_model.runStepsRedistributed(
                        chunk,
                        self._steps_executed,
                        r_interval,
                        r_fraction,
                        r_mode,
                        r_empty,
                        r_allowed,
                        r_basis,
                    )
                )
            else:
                done = int(cpp_model.runSteps(chunk))
            self._steps_executed += done
            if done < chunk:
                if cpp_model.interactions().totalAvailableSites() == 0:
                    raise Error("No more available processes.")
                raise Error(
                    "Total transition rate is zero or non-finite; "
                    "no active process has a positive rate."
                )
            remaining -= done
        return self.simulation_time

    def _run_fast(
        self,
        control_parameters: _CoreKMCControlParameters,
        trajectory_filename: str | None,
        trajectory_type: str | None,
        analysis: Sequence[_CoreKMCAnalysisPlugin] | None,
        breakers: Sequence[_CoreKMCBreakerPlugin] | None,
        redistribution: RandomRedistribution | None = None,
    ) -> None:
        """Execute the KMC loop with C++ chunked stepping, bit-identical to _core."""
        use_trajectory = True
        if trajectory_filename is None:
            use_trajectory = False
            prettyPrint(
                " KMCLib: WARNING: No trajectory filename given -> no trajectory will be saved."
            )
        elif not isinstance(trajectory_filename, str):
            raise Error(
                "\nThe 'trajectory_filename' input to the KMCLattice model run function\nmust be given as string."
            )

        resolved_type = (
            "lattice" if trajectory_type is None else trajectory_type
        )
        if not isinstance(resolved_type, str):
            raise Error("The 'trajectory_type' input must given as a string.")

        if analysis is None:
            analysis_list: list[Any] = []
        else:
            analysis_list = list(
                checkSequenceOf(
                    analysis,
                    _CoreKMCAnalysisPlugin,
                    "Each element in the 'analyis' list must be an instance of KMCAnalysisPlugin.",
                )
            )

        if breakers is None:
            breaker_list: list[Any] = []
        else:
            breaker_list = list(
                checkSequenceOf(
                    breakers,
                    _CoreKMCBreakerPlugin,
                    "Each element in the 'breakers' list must be an instance of KMCBreakerPlugin.",
                )
            )

        if (
            int(_Backend.MPICommons.size()) > 1
            and control_parameters.rngType() == _Backend.DEVICE
        ):
            raise Error(
                "DEVICE random number generator cannot be synchronized across "
                "multiple MPI ranks; use a deterministic RNG such as 'MT', "
                "'MINSTD', 'RANLUX24', or 'RANLUX48'."
            )

        if not _Backend.setRngType(control_parameters.rngType()):
            raise Error(
                "DEVICE random number generator is not supported by your system, "
                "or the std::random_device in the standard C++ library you use "
                "is implemented using a pseudo random number generator (entropy=0)."
            )
        _Backend.seedRandom(
            control_parameters.timeSeed(),
            control_parameters.seed(),
        )

        if redistribution is not None:
            for ap in analysis_list:
                if isinstance(ap, _CoreOnTheFlyMSD):
                    raise Error(
                        "OnTheFlyMSD cannot be combined with "
                        "RandomRedistribution because non-local random "
                        "redistribution breaks continuous atom-ID trajectories."
                    )

        prettyPrint(" KMCLib: setting up the backend C++ object.")
        if redistribution is not None:
            cpp_model = self._ensure_redistribution_backend()
        else:
            cpp_model = self._backend()
        cpp_timer = getattr(self, "_KMCLatticeModel__cpp_timer", None)
        if cpp_timer is None:
            raise Error("Backend simulation timer was not initialized.")

        r_interval = 1
        r_fraction = 0.05
        r_mode = 0
        r_empty: list[int] = []
        r_allowed: list[int] = []
        r_basis: list[int] = []
        if redistribution is not None:
            (
                r_interval,
                r_fraction,
                r_mode,
                r_empty,
                r_allowed,
                r_basis,
                r_seed64,
            ) = redistribution.resolve_for_backend(
                self._configuration,
                int(cpp_model.latticeMap().nBasis()),
                fallback_seed=int(control_parameters.seed()),
            )
            cpp_model.seedRedistribution(r_seed64)
            self._redist_seeded = True

        verbosity = int(getattr(self, "_KMCLatticeModel__verbosity_level", 0))
        if verbosity > 9:
            print_match = getattr(
                self, "_KMCLatticeModel__printMatchInfo", None
            )
            if callable(print_match):
                print_match(cpp_model)

        if cpp_model.interactions().totalAvailableSites() == 0:
            raise Error(
                "No available processes. None of the processes defined as input "
                "match any position in the configuration. Change the initial "
                "configuration or processes to run KMC."
            )
        initial_rate = float(cpp_model.interactions().totalRate())
        if not math.isfinite(initial_rate) or initial_rate <= 0.0:
            raise Error(
                "Total transition rate is zero or non-finite. Every matched "
                "process has a zero rate; check the rate constants or custom "
                "rate calculator."
            )

        t0 = cpp_timer.simulationTime()
        last_time = t0
        trajectory: Any = None
        if use_trajectory:
            if resolved_type == "lattice":
                trajectory = LatticeTrajectory(
                    trajectory_filename=trajectory_filename,
                    configuration=self._configuration,
                )
            elif resolved_type == "xyz":
                trajectory = XYZTrajectory(
                    trajectory_filename=trajectory_filename,
                    configuration=self._configuration,
                )
            else:
                raise Error(
                    "The 'trajectory_type' input must be either 'lattice' or 'xyz'."
                )
            trajectory.append(
                simulation_time=t0,
                step=0,
                configuration=self._configuration,
            )

        for ap in analysis_list:
            ap.setup(0, t0, self._configuration)

        n_steps = int(control_parameters.numberOfSteps())
        n_dump = control_parameters.dumpInterval()
        n_analyse = int(control_parameters.analysisInterval())
        dump_time = control_parameters.dumpTimeInterval()

        for breaker in breaker_list:
            breaker.setup(0, t0, self._configuration)
            b_interval = breaker.interval()
            if isinstance(b_interval, bool) or not isinstance(
                b_interval, (int, np.integer)
            ):
                raise Error(
                    "Breaker interval() must return a positive integer."
                )
            if int(b_interval) < 1:
                raise Error(
                    "Breaker interval() must return a positive integer."
                )

        prettyPrint(
            f" KMCLib: Runing for {n_steps:d} steps, starting from time: {t0:f}\n"
        )

        # Fuse pure built-in plugins (OnTheFlyMSD, TimeAveragedComposition,
        # EventCounter) directly into the C++ stepping loop when
        # dump_time is None and analysis_interval == 1.
        fused_msd_plugins: list[Any] = []
        fused_msd_backends: list[Any] = []
        fused_comp_plugins: list[TimeAveragedComposition] = []
        fused_event_plugins: list[EventCounter] = []
        all_fused = False
        if (
            dump_time is None
            and analysis_list
            and n_analyse == 1
            and len({id(ap) for ap in analysis_list}) == len(analysis_list)
        ):
            all_fused = True
            for ap in analysis_list:
                if "registerStep" in getattr(ap, "__dict__", ()):
                    all_fused = False
                    break
                if (
                    isinstance(ap, _CoreOnTheFlyMSD)
                    and type(ap).registerStep is _CoreOnTheFlyMSD.registerStep
                ):
                    candidate = getattr(ap, "_OnTheFlyMSD__backend", None)
                    if candidate is None:
                        all_fused = False
                        break
                    fused_msd_plugins.append(ap)
                    fused_msd_backends.append(candidate)
                elif (
                    isinstance(ap, TimeAveragedComposition)
                    and type(ap).registerStep
                    is TimeAveragedComposition.registerStep
                ):
                    fused_comp_plugins.append(ap)
                elif (
                    isinstance(ap, EventCounter)
                    and type(ap).registerStep is EventCounter.registerStep
                ):
                    fused_event_plugins.append(ap)
                else:
                    all_fused = False
                    break
            if not all_fused:
                fused_msd_plugins.clear()
                fused_msd_backends.clear()
                fused_comp_plugins.clear()
                fused_event_plugins.clear()

        single_fused_msd = (
            all_fused
            and len(fused_msd_backends) == 1
            and not fused_comp_plugins
            and not fused_event_plugins
        )

        try:
            step = 0
            if dump_time is not None:
                time_step = 0
                while step < n_steps:
                    step += 1
                    if cpp_model.interactions().totalAvailableSites() == 0:
                        raise Error("No more available processes.")
                    step_rate = float(cpp_model.interactions().totalRate())
                    if not math.isfinite(step_rate) or step_rate <= 0.0:
                        raise Error(
                            "Total transition rate is zero or non-finite; "
                            "no active process has a positive rate."
                        )
                    time_before = cpp_timer.simulationTime()
                    cpp_model.propagateTime()
                    time_after = cpp_timer.simulationTime()
                    if (time_after - last_time) >= dump_time:
                        time_step += 1
                        sample_time = t0 + time_step * dump_time
                        prettyPrint(
                            f" KMCLib: {step - 1:14d} steps executed. time: {sample_time:20.10e}"
                        )
                        last_time = sample_time
                        if use_trajectory:
                            trajectory.append(
                                simulation_time=time_before,
                                step=step - 1,
                                configuration=self._configuration,
                            )
                    cpp_model.singleStep()
                    if redistribution is not None and step % r_interval == 0:
                        cpp_model.redistribute(
                            r_fraction, r_mode, r_empty, r_allowed, r_basis
                        )
                    self._steps_executed += 1
                    now = cpp_timer.simulationTime()
                    if step % n_analyse == 0:
                        for ap in analysis_list:
                            ap.registerStep(step, now, self._configuration)
                    break_the_loop = False
                    for b in breaker_list:
                        if step % b.interval() == 0:
                            break_the_loop = b.evaluate(
                                step, now, self._configuration
                            )
                            if break_the_loop:
                                break
                    if break_the_loop:
                        break
            else:
                has_py_analysis = bool(analysis_list) and not all_fused
                breaker_intervals = [int(b.interval()) for b in breaker_list]
                while step < n_steps:
                    remaining = n_steps - step
                    chunk = min(remaining, _MAX_CPP_CHUNK)
                    if n_dump is not None:
                        to_dump = int(n_dump) - (step % int(n_dump))
                        if to_dump < chunk:
                            chunk = to_dump
                    if has_py_analysis:
                        to_analyse = n_analyse - (step % n_analyse)
                        if to_analyse < chunk:
                            chunk = to_analyse
                    for b_int in breaker_intervals:
                        if b_int <= 0:
                            chunk = 1
                            break
                        to_break = b_int - (step % b_int)
                        if to_break < chunk:
                            chunk = to_break

                    if single_fused_msd:
                        done = int(
                            cpp_model.runStepsWithMSD(
                                chunk, cpp_timer, fused_msd_backends[0]
                            )
                        )
                        if done > 0:
                            msd_plugin = fused_msd_plugins[0]
                            prev_n = int(
                                getattr(
                                    msd_plugin,
                                    "_OnTheFlyMSD__n_steps",
                                    0,
                                )
                            )
                            setattr(  # noqa: B010
                                msd_plugin,
                                "_OnTheFlyMSD__n_steps",
                                prev_n + done,
                            )
                    elif all_fused:
                        comp_specs = [
                            comp._export_cpp_state()
                            for comp in fused_comp_plugins
                        ]
                        event_specs = [
                            ev._export_cpp_state() for ev in fused_event_plugins
                        ]
                        if redistribution is not None:
                            done_raw, comp_out, event_out = (
                                cpp_model.runStepsFusedRedistributed(
                                    chunk,
                                    cpp_timer,
                                    step,
                                    comp_specs,
                                    event_specs,
                                    r_interval,
                                    r_fraction,
                                    r_mode,
                                    r_empty,
                                    r_allowed,
                                    r_basis,
                                )
                            )
                        else:
                            done_raw, comp_out, event_out = (
                                cpp_model.runStepsFused(
                                    chunk,
                                    cpp_timer,
                                    step,
                                    fused_msd_backends,
                                    comp_specs,
                                    event_specs,
                                )
                            )
                        done = int(done_raw)
                        if done > 0:
                            for msd_plugin in fused_msd_plugins:
                                prev_n = int(
                                    getattr(
                                        msd_plugin,
                                        "_OnTheFlyMSD__n_steps",
                                        0,
                                    )
                                )
                                setattr(  # noqa: B010
                                    msd_plugin,
                                    "_OnTheFlyMSD__n_steps",
                                    prev_n + done,
                                )
                        for comp, state in zip(
                            fused_comp_plugins, comp_out, strict=True
                        ):
                            comp._import_cpp_state(state)
                        for ev, state in zip(
                            fused_event_plugins, event_out, strict=True
                        ):
                            ev._import_cpp_state(state, done)
                    else:
                        if redistribution is not None:
                            done = int(
                                cpp_model.runStepsRedistributed(
                                    chunk,
                                    step,
                                    r_interval,
                                    r_fraction,
                                    r_mode,
                                    r_empty,
                                    r_allowed,
                                    r_basis,
                                )
                            )
                        else:
                            done = int(cpp_model.runSteps(chunk))

                    step += done
                    self._steps_executed += done
                    if done < chunk:
                        if cpp_model.interactions().totalAvailableSites() == 0:
                            raise Error("No more available processes.")
                        raise Error(
                            "Total transition rate is zero or non-finite; "
                            "no active process has a positive rate."
                        )

                    now = cpp_timer.simulationTime()
                    if n_dump is not None and (step % int(n_dump) == 0):
                        prettyPrint(
                            f" KMCLib: {step:d} steps executed. time: {now:20.10e} "
                        )
                        if use_trajectory:
                            trajectory.append(
                                simulation_time=now,
                                step=step,
                                configuration=self._configuration,
                            )

                    if has_py_analysis and (step % n_analyse == 0):
                        for ap in analysis_list:
                            ap.registerStep(step, now, self._configuration)

                    break_the_loop = False
                    for b in breaker_list:
                        if step % b.interval() == 0:
                            break_the_loop = b.evaluate(
                                step, now, self._configuration
                            )
                            if break_the_loop:
                                break
                    if break_the_loop:
                        break
        finally:
            if use_trajectory and trajectory is not None:
                trajectory.flush()
            for ap in analysis_list:
                ap.finalize()

    def run(
        self,
        control_parameters: _CoreKMCControlParameters | None = None,
        trajectory_filename: str | os.PathLike[str] | None = None,
        trajectory_type: str | None = None,
        analysis: Sequence[_CoreKMCAnalysisPlugin] | None = None,
        breakers: Sequence[_CoreKMCBreakerPlugin] | None = None,
        *,
        quiet: bool = False,
        steps: int | None = None,
        dump_interval: int | None = None,
        analysis_interval: int | None = None,
        seed: int | None = None,
        dump_time_interval: float | None = None,
        rng_type: str | None = None,
        redistribution: RandomRedistribution | None = None,
    ) -> None:
        """Run the KMC simulation loop.

        :param control_parameters: Simulation step and RNG control parameters.
            May be omitted when shorthand parameters such as ``steps`` are given.
        :param trajectory_filename: Output trajectory path (``str`` or
            :class:`pathlib.Path`), or ``None`` to skip trajectory output.
        :param trajectory_type: ``"lattice"`` (default) or ``"xyz"``.
        :param analysis: Sequence of analysis plugins (empty sequence is
            treated as ``None``).
        :param breakers: Sequence of breaker plugins (empty sequence is
            treated as ``None``).
        :param quiet: When ``True``, suppress ``KMCLib:`` progress banners
            printed to ``stdout``.
        :param steps: Shorthand for ``KMCControlParameters(number_of_steps=...)``.
        :param dump_interval: Shorthand dump interval when ``control_parameters``
            is omitted.
        :param analysis_interval: Shorthand analysis interval when
            ``control_parameters`` is omitted.
        :param seed: Shorthand RNG seed when ``control_parameters`` is omitted.
        :param dump_time_interval: Shorthand equidistant dump interval when
            ``control_parameters`` is omitted.
        :param rng_type: Shorthand RNG algorithm name when ``control_parameters``
            is omitted.
        :param redistribution: Optional :class:`RandomRedistribution` policy
            executed natively in C++ after every ``interval`` steps. Overrides
            any policy attached at model construction when provided.
        """
        if redistribution is not None and not isinstance(
            redistribution, RandomRedistribution
        ):
            raise TypeError(
                "'redistribution' must be a RandomRedistribution instance or None"
            )
        active_redistribution = (
            self._redistribution if redistribution is None else redistribution
        )
        has_shorthand = any(
            val is not None
            for val in (
                steps,
                dump_interval,
                analysis_interval,
                seed,
                dump_time_interval,
                rng_type,
            )
        )
        if has_shorthand:
            if control_parameters is not None:
                raise Error(
                    "Pass either 'control_parameters' or shorthand run parameters "
                    "(steps, seed, dump_interval, ...), not both."
                )
            control_parameters = KMCControlParameters(
                number_of_steps=steps,
                dump_interval=dump_interval,
                analysis_interval=analysis_interval,
                seed=seed,
                dump_time_interval=dump_time_interval,
                rng_type=rng_type,
            )

        if not isinstance(control_parameters, _CoreKMCControlParameters):
            raise Error(
                "\nThe 'control_parameters' input to the KMCLatticeModel run funtion\n"
                "must be an instance of type KMCControlParameters."
            )

        resolved_trajectory: str | None
        if isinstance(trajectory_filename, os.PathLike):
            path = Path(trajectory_filename)
            path.parent.mkdir(parents=True, exist_ok=True)
            resolved_trajectory = os.fspath(path)
        else:
            resolved_trajectory = trajectory_filename

        resolved_analysis = (
            None
            if analysis is not None
            and isinstance(analysis, (list, tuple))
            and len(analysis) == 0
            else analysis
        )
        resolved_breakers = (
            None
            if breakers is not None
            and isinstance(breakers, (list, tuple))
            and len(breakers) == 0
            else breakers
        )

        context = suppress_output() if quiet else contextlib.nullcontext()
        with context:
            self._run_fast(
                control_parameters=control_parameters,
                trajectory_filename=resolved_trajectory,
                trajectory_type=trajectory_type,
                analysis=resolved_analysis,
                breakers=resolved_breakers,
                redistribution=active_redistribution,
            )

    def __repr__(self) -> str:
        return (
            f"{type(self).__name__}(n_sites={len(self.configuration.sites())}, "
            f"simulation_time={self.simulation_time:.6g})"
        )
