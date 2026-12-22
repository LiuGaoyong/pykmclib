# Analysis & Breakers

Plugins hook directly into the kMC loop without requiring trajectory files on disk.

## Built-in Analysis Plugins (`pykmclib.analysis`)

| Plugin | Purpose | Recommended `analysis_interval` |
| :--- | :--- | :--- |
| `TimeAveragedComposition` | Exact **residence-time-weighted** block averages & standard errors of species counts and coverages | `1` (exact) |
| `EventCounter` | Exact execution counts, rates, and turnover frequencies (TOF) for selected process indices | `1` (required) |
| `OnTheFlyMSD` | On-the-fly mean square displacement with error estimates (x, y, z, xy, xz, yz, xyz); **C++ fused fast path** | `1` (required for accurate short lags & C++ fusion) |
| `Composition` | Upstream step-averaged composition blocks (kept for KMCLib compatibility) | `1` |
| `ProcessStatistics` | Upstream time-binned process statistics (optionally spatially resolved) | `1` |
| `TimeStepDistribution` | Histogram of kMC waiting times $\Delta t$ | `1` |

### Why Residence-Time Weighting Matters

In rejection-free kMC, the system resides in state $i$ for a random waiting time $\Delta t_i$ with mean $1 / R_{\text{tot}}(i)$. High-energy configurations typically have larger escape rates $R_{\text{tot}}(i)$ and shorter lifetimes than low-energy configurations.

- **Step-averaged** estimators (`Composition`) weight every step equally, over-sampling short-lived excited states.
- **Residence-time-weighted** estimators (`TimeAveragedComposition`) integrate each state over its exact waiting time:

$$\langle O \rangle = \frac{\sum_k O(t_k)\,\Delta t_k}{\sum_k \Delta t_k}$$

```python
from pykmclib import TimeAveragedComposition

comp = TimeAveragedComposition(time_interval=5.0)
model.run(
    steps=200_000,
    dump_interval=200_000,
    analysis_interval=1,
    seed=1,
    analysis=[comp],
    quiet=True,
)

print("Completed blocks:", comp.n_blocks)
print("Mean coverages:", comp.mean_coverages(skip_blocks=2))
print("Std errors:", comp.std_errors(skip_blocks=2))
```

### Counting Reactions & Turnover Frequency (`EventCounter`)

```python
from pykmclib import EventCounter

counter = EventCounter(processes=[3, 4, 5, 6], skip_steps=50_000)
model.run(
    steps=150_000,
    dump_interval=150_000,
    analysis_interval=1,
    seed=1,
    analysis=[counter],
    quiet=True,
)

print("Total reactions:", counter.count)
print("Per process:", counter.per_process)
print("TOF (site^-1 time^-1):", counter.tof())
```

### On-the-Fly Mean Square Displacement (`OnTheFlyMSD`)

```python
from pykmclib import OnTheFlyMSD

msd = OnTheFlyMSD(history_steps=200, n_bins=100, t_max=50.0, track_type="B")
model.run(
    steps=200_000,
    dump_interval=200_000,
    analysis_interval=1,
    seed=2014,
    analysis=[msd],
    quiet=True,
)

cutoff = msd.safeCutoff()
t = msd.timeSteps()[:cutoff]
msd_x = msd.results()[0, :cutoff]  # 0:x, 1:y, 2:z, 3:xy, 4:xz, 5:yz, 6:xyz
std_x = msd.stdDev()[0, :cutoff]
```

!!! tip "Automatic C++ Fusion"
    When `analysis` consists of any combination of `OnTheFlyMSD`, `TimeAveragedComposition`, and `EventCounter` with `analysis_interval=1` and `dump_time_interval=None`, `KMCLatticeModel.run()` automatically fuses `propagateTime()`, `singleStep()`, and plugin updates directly inside C++ (`runStepsWithMSD` / `runStepsFused`), matching the Python loop bit-for-bit with near-zero overhead.

## Writing a Custom Analysis Plugin

Subclass `KMCAnalysisPlugin` and override `setup`, `registerStep`, and (optionally) `finalize` / `printResults`:

```python
from pykmclib import KMCAnalysisPlugin


class MagnetizationTracker(KMCAnalysisPlugin):
    def setup(self, step, time, configuration):
        self.up_id = configuration.species_index("U")
        self.prev_time = time
        self.prev_m = self._magnetization(configuration)
        self.weighted_m = 0.0
        self.total_time = 0.0

    def _magnetization(self, configuration):
        ids = configuration.type_indices()  # fast int32 array
        frac_up = (ids == self.up_id).mean()
        return abs(2.0 * frac_up - 1.0)

    def registerStep(self, step, time, configuration):
        dt = time - self.prev_time
        self.weighted_m += self.prev_m * dt
        self.total_time += dt
        self.prev_time = time
        self.prev_m = self._magnetization(configuration)

    @property
    def mean_magnetization(self):
        return (
            self.weighted_m / self.total_time
            if self.total_time > 0
            else self.prev_m
        )
```

## Breakers (`pykmclib.plugins`)

### `TimeLimitBreaker`

Stop a run cleanly as soon as the physical simulation clock reaches `max_time`:

```python
from pykmclib import TimeLimitBreaker

breaker = TimeLimitBreaker(max_time=100.0, interval=50)
model.run(
    steps=10_000_000,
    dump_interval=100_000,
    seed=1,
    breakers=[breaker],
    quiet=True,
)

if breaker.triggered:
    print(f"Reached t={breaker.stop_time:.3f} at step {breaker.stop_step}")
```

Setting `interval=50` (instead of `1`) lets `KMCLatticeModel` execute 50-step chunks in C++ between time checks, keeping overhead near zero.

### Custom Breaker (`KMCBreakerPlugin`)

Subclass `KMCBreakerPlugin` to stop on physical conditions such as surface poisoning (see [ZGB CO Oxidation](../examples/zgb.md)):

```python
from pykmclib import KMCBreakerPlugin


class PoisonedBreaker(KMCBreakerPlugin):
    def interval(self) -> int:
        # Check every step for absorbing states so the loop stops before the
        # next step encounters zero available processes.
        return 1

    def evaluate(self, step, time, configuration) -> bool:
        counts = configuration.type_counts()
        return counts["E"] == 0 and (counts["CO"] == 0 or counts["O"] == 0)
```
