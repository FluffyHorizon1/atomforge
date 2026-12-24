# Contributing to atomforge

Thank you for helping with atomforge. This repository is **header-only C++17** (the implementation lives under `include/atomforge/`, with a small CLI in `src/`).

## Licence

Copyright (c) 2026 Secured Cyber Solutions Ltd. All rights reserved.

atomforge is proprietary software, licensed under the [Secured Cyber Solutions Proprietary Software Licence v1.0](LICENSE). It is **not open source**: no use, copying, modification or distribution is permitted without written permission from SCS. Third-party components are listed in [NOTICE](NOTICE).

By contributing, you confirm that you have the right to submit the change and that SCS may use it under that licence.

## Branch and pull-request workflow

- Do your work on a **new branch**. Open a pull request for review.
- **Never push to `main` or to any `release/*` branch.** Do not merge, close, tag, or change repository settings unless the owner has approved that specific action.
- Prefer a short, descriptive branch name (`fix/…`, `docs/…`, `chore/…`, `feat/…`, `ci/…`, `test/…`).
- Keep pull requests focused. Describe what changed and how you tested it.

## Build and test

`main` builds the CLI and the CTest suite in `tests/` together (`-DATOMFORGE_BUILD_TESTS=OFF` leaves the suite out).

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release && cmake --build build -j
./build/atomforge validate          # 17 elements vs experiment
./build/atomforge relax L1_2 Cu Au  # one structure + elastic constants
./build/atomforge search Cu Au --out out/CuAu   # full binary search -> out/CuAu/
```

`--out` keeps the search out of `results/` (`out/` is in `.gitignore`): without it, `search Cu Au` run from the
repository root overwrites `results/CuAu/`, a committed record.

Please run `./build/atomforge validate` and the test suite before opening a pull request:

```bash
ctest --test-dir build --output-on-failure
```

The README's [Testing](README.md#testing) section lists the entries and their labels; `ctest --test-dir build -LE slow`
leaves out the slow ones. Several entries need `python3`, and CI fails on a skipped test outside the allow-list of
`tests/check_ctest_skips.py`.

## Code style

- C++17, no compiler extensions required of contributors. Keep the library **header-only**.
- Prefer small, focused headers under `include/atomforge/`. Match the existing 4-space indentation, naming, and include style.
- Do not add a build-time dependency without a clear reason in the pull request.
- Leave committed `results/` fixtures in place unless a change is specifically about them.

Licensing enquiries: https://securedcybersolutions.co.uk
