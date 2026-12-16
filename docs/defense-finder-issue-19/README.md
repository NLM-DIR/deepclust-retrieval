# Apply the DefenseFinder 1.2.0 fix for unordered protein input

This patch fixes the missing `best_solution.tsv` error reported in [issue #19](https://github.com/mdmparis/defense-finder/issues/19). In unordered mode, DefenseFinder reads MacSyFinder’s `all_systems.tsv` using its column names. It leaves the system start and end blank because gene order is unknown.

The patch targets DefenseFinder **v1.2.0**, commit `dbed57011127f74985af58ddb40deb1aa1f42c5b`. It was tested with MacSyFinder **2.1.3**. The original issue was reported against DefenseFinder 1.0.9.

Activate the Python environment where you run DefenseFinder 1.2.0. You need Git, curl, pip, setuptools, wheel, and the existing DefenseFinder dependencies. Run the Bash block below in a directory where you can create a new checkout. It downloads the [patch](defense-finder-issue19-v1.2.0.patch), checks that it applies to v1.2.0, runs the tests, and installs the patched package into the active environment.

```bash
(
  set -e
  curl --fail --show-error --location --output defense-finder-issue19-v1.2.0.patch \
    https://raw.githubusercontent.com/NLM-DIR/deepclust-retrieval/main/docs/defense-finder-issue-19/defense-finder-issue19-v1.2.0.patch
  git clone --depth 1 --branch v1.2.0 https://github.com/mdmparis/defense-finder.git defense-finder-issue19
  cd defense-finder-issue19
  git apply --check ../defense-finder-issue19-v1.2.0.patch
  git apply ../defense-finder-issue19-v1.2.0.patch
  python -m unittest discover -s test -p 'test_unordered.py' -v
  python -m pip install --no-deps --no-build-isolation --force-reinstall .
  cd ..
  python -m unittest discover -s defense-finder-issue19/test -p 'test_unordered.py' -v
)
```

Both test runs should report `Ran 5 tests` and `OK`. The second run exercises the installed package from outside the source checkout. You can then use your usual `defense-finder run --db-type unordered` command on a protein FASTA.

On a clean v1.2.0 checkout with MacSyFinder 2.1.3, all five regression tests passed before and after installation. In a separate command-line test, the patched unordered report agreed with the native MacSyFinder tables for all seven fixture model matches. All three ordered output tables were byte-identical before and after patching.
