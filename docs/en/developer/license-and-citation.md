# License & Citation

## License (`GPL-3.0-only`)

`pykmclib` is distributed strictly under the **GNU General Public License version 3 only (`GPL-3.0-only`)**.

- **Upstream alignment**: Upstream [KMCLib](https://github.com/leetmaa/KMCLib) (Copyright © 2012–2016 Mikael Leetmaa) licenses every source file under GNU General Public License version 3 without an "or any later version" clause (`GPL-3.0-only`). As a derivative work linking against KMCLib's C++ core, `pykmclib` remains strictly `GPL-3.0-only` under GPLv3 §§5(c) and 14.
- **Modification notice (GPLv3 §5(a))**: `pykmclib` includes packaging, pybind11 bindings, C++ fast-path bindings, typed Python subclasses, plugins, CLI, examples, and bilingual documentation by LiuGaoyong (Copyright © 2026 LiuGaoyong).
- **License files**: Both `LICENSE` (GPLv3 full text) and `third_party/KMCLib/LICENSE.txt` are included in every sdist and wheel.
- **Corresponding source (GPLv3 §6(d))**: Complete corresponding source code for every published wheel is distributed via the matching PyPI source distribution (`.tar.gz`) and tagged GitHub Releases at <https://github.com/LiuGaoyong/pykmclib/releases>.

### Third-Party Components

| Component | Location / Role | License | Shipped in sdist / wheel |
| :--- | :--- | :--- | :--- |
| KMCLib (Mikael Leetmaa) | `third_party/KMCLib/` & `src/pykmclib/_core/` | `GPL-3.0-only` | C++ core in sdist (compiled into wheel); `_core/` in both |
| Solar Designer MD5 | `third_party/KMCLib/c++/externals/zip/md5.tar.gz` | Public Domain (permissive fallback) | Included in sdist; compiled into `_backend` in wheel |
| pybind11 | Build-time C++ binding headers | `BSD-3-Clause` | Build dependency only |
| CppUnit 1.12.1 | `third_party/KMCLib/c++/externals/zip/cppunit-1.12.1.tar.gz` | `LGPL-2.1` | Git snapshot only; excluded from sdist and wheels |
| NumPy / PyYAML / tomli | Runtime Python dependencies (`numpy`, `pyyaml`, and `tomli` on Python 3.10) | `BSD-3-Clause` / `MIT` | Installed separately as dependencies |

## Citation

When publishing research using `pykmclib`, please cite the original KMCLib papers:

```bibtex
@article{Leetmaa2014KMCLib,
  author  = {Leetmaa, Mikael and Skorodumova, Natalia V.},
  title   = {KMCLib: A general framework for lattice kinetic Monte Carlo (KMC) simulations},
  journal = {Computer Physics Communications},
  volume  = {185},
  number  = {9},
  pages   = {2340--2349},
  year    = {2014},
  doi     = {10.1016/j.cpc.2014.04.017}
}

@article{Leetmaa2015KMCLib11,
  author  = {Leetmaa, Mikael and Skorodumova, Natalia V.},
  title   = {KMCLib 1.1: Extended random number support and technical updates},
  journal = {Computer Physics Communications},
  volume  = {191},
  pages   = {119--124},
  year    = {2015},
  doi     = {10.1016/j.cpc.2015.06.016}
}
```

If you use `OnTheFlyMSD`, please additionally cite:

```bibtex
@article{Leetmaa2015MSD,
  author  = {Leetmaa, Mikael and Skorodumova, Natalia V.},
  title   = {Mean square displacements with error estimates from non-equidistant time-step kinetic Monte Carlo simulations},
  journal = {Computer Physics Communications},
  volume  = {191},
  pages   = {119--124},
  year    = {2015},
  doi     = {10.1016/j.cpc.2015.02.006}
}
```
