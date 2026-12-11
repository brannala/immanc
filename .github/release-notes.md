immanc tests whether individuals are immigrants or have recent immigrant ancestry,
from multilocus genotypes (Rannala & Mountain 1997, *PNAS* 94:9197–9201).

Release 5.1 is a modernized version of release 5.0 (1998). With the same data and
seed it reproduces release 5.0, apart from these bug fixes:

* **Input files with Windows (CRLF) line endings were misread** by release 5.0,
  giving wrong allele counts and wrong results with no warning.
* **Tied likelihood ratios were counted inconsistently**, which could shift Alpha
  (by up to 0.16 in tests on a small data set) and Power.
* **The critical value for the power estimates was off**: a 5.26% test when 5% was
  requested, and wrong for any significance level whose reciprocal is not an integer.
* Names are no longer truncated in the output; malformed input is reported with
  line numbers; command-line options; normal exit.

See the README for the full list, usage and output format.

## Downloads

| file | for |
|---|---|
| `immanc-5.1-macos-universal.tar.gz` | macOS 11 or later, Apple Silicon and Intel |
| `immanc-5.1-linux-x86_64.tar.gz` | Linux x86_64 (statically linked: any distribution) |
| `immanc-5.1-windows-x86_64.zip` | Windows 10/11, 64-bit |

Each contains the program, the README and an example data set. Quick check:

    ./immanc -i examples/example.txt -g 1 -d

The executables are not signed. On macOS, if a browser-downloaded copy is blocked
("cannot be verified"), run `xattr -d com.apple.quarantine immanc` once. On Windows,
SmartScreen may ask for confirmation ("More info" → "Run anyway"). Double-clicking
`immanc.exe` starts the interactive prompts; for command-line use, run it from a
Command Prompt or PowerShell window.

To build from source instead: `make` (any C99 compiler).
