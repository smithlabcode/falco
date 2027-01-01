# Contributing to Falco

Usually the best way to start is by [creating an issue].

Patches may be submitted using GitHub pull requests (PRs). All commits must be
signed off by the developer (--signoff) which indicates that you agree to the
Developer Certificate of Origin. Patch discussion will happen either directly on
the GitHub PR or in a corresponding issue. Design pre-work and general
discussion should occur in a corresponding issue. Anyone can provide feedback in
the issues and all discussion is welcome. Decisions on whether to merge patches
will be handled by the maintainer.

If you want to contribute but are uncertain about how to start, please contact
the maintainer.

## Who may contribute

All contributions made by humans are welcome. Only humans may be contributors
and accept the associated accountability. See the [agents file] for details.

## License

Falco is licensed using the MIT license [license]. All code submitted to the
project is required to carry that license.

## Certificate of Origin

In order to get a clear contribution chain of trust we use the
[signed-off-by language] used by the Linux kernel project.

## Tips on making a PR

- A good PR almost always corresponds to an issue (e.g., a bug report or feature
  request).
- PRs tend to be better if they modify fewer files and make smaller
  modifications. Among other benefits, this makes PRs easier to review.
- If you can, run your code through the steps in the `linux-system-tests.yml`,
  `macos-system-tests.yml` and `static-analysis.yml` files found in the
  [workflows] directory.
- Before making changes to the source, check that the fresh clone of Falco
  builds and passes all tests on your system(s).

## Coding Style

The coding style for Falco can be found in the code itself and in the
[clang-format] config file in the root of the source tree. Likely you will write
code in your preferred style and run `clang-format` to format code afterward.

[creating an issue]:https://github.com/smithlabcode/falco/issues
[license]:LICENSE
[agents file]:AGENTS.md
[signed-off-by language]:https://developercertificate.org
[workflows]:.github/workflows
[clang-format]:.clang-format
