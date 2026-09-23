# Third-party components

The repository vendors a minimal set of third-party headers under
`third_party/` so that the C++ build has no external dependencies. Each keeps
its own licence.

| Component | Location | Licence | Copyright |
|---|---|---|---|
| GUDHI (flag-complex edge collapser, debug utilities) | `third_party/gudhi_minimal/` | MIT | Copyright (C) 2020 Inria |
| Boost (subset: container, move, intrusive, core, config, assert, mp11, predef, preprocessor) | `third_party/boost_minimal/` | Boost Software License 1.0 | Copyright respective authors |

Both licences are permissive and compatible with the MIT licence of this
repository. The Boost subset was determined by compiling
`src/gudhi_collapse_mode.cpp` against a full Boost checkout and vendoring only
the headers actually pulled in; see `third_party/boost_minimal/README.md`.

GUDHI: https://gudhi.inria.fr — note that GUDHI as a whole mixes MIT and GPL-3
modules. Only MIT-licensed files are vendored here.

Boost: https://www.boost.org — https://www.boost.org/LICENSE_1_0.txt
