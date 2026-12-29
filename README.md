# The sharp separation threshold for TV recovery

How far apart must spikes be for their low-frequency Fourier coefficients
to determine them uniquely by minimum total variation?

On the unit circle, let $\Delta$ be the least circular distance between
spikes and observe the coefficients at $-m,\ldots,m$, with $m\ge1$.
The sharp universal guarantee is

$$
 (m+1)\Delta \ge S_* = 1.00542743404204161968178090160367\ldots .
$$

The guarantee includes equality, arbitrary complex amplitudes and every
finite complex Borel measure as a competitor. At $m=54$, strict failures
approach the threshold from below. The decimal is truncated. Three
equations in [Section 2](angle-proof/README.md#2-the-cell-that-determines-the-constant)
specify the exact value.

## Read the result

- [Overview](guide/short-proof.md) explains how a failure would force a single inequality.
- [Full computer-assisted proof](angle-proof/README.md) derives the bound by matching angles and controlling one square.
- [Counterexample by hand](lower-bound/one-sign.md) disproves the proposed asymptotic threshold of one without running code.
- [Grid counterexample](lower-bound/grid.md) gives a separate example at $m=219$ with 216 unit signs.
- [Transcendence](guide/transcendence.md) shows why the exact constant is transcendental.

## Check the result

Run from the repository root on 64-bit Linux with Python 3.11, development
headers and GCC with C++20 support. Keep Python assertions enabled.

~~~sh
python3.11 tools/check_integrity.py
python3.11 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python verification/check_grid.py
python verification/check_score.py
~~~

The inventory checks every distributed file against its SHA-256 digest.
The two quick checks verify the grid example and the root isolation with
the rational bounds used in the transcendence argument. The grid check
uses only the Python standard library.

**Full verification** requires the compressed inputs included here.
Choose the worker count according to available CPUs. The recorded run
with 44 workers took 3 hours 28 minutes.

~~~sh
cd angle-proof
mkdir -p .verification
g++ -O3 -std=c++20 -shared -fPIC $(python -m pybind11 --includes) dyadic.cc -o .verification/dyadic.so
PYTHONPATH=.verification python verify.py 44
~~~

The final line should read

~~~text
PASS 24578 ordinary strips plus equality for 8239 cases
~~~

The trial files supply candidate functions. The checker recomputes the
bounds and checks that the parameter intervals cover each case.
[Section 8](angle-proof/README.md#8-checking-the-inequalities) describes
the arithmetic. This is a numerical verification of the inequalities
used by the mathematical argument. Reading the argument is part of
auditing the proof.

## Which proof is this?

The December 19, 2026 proof used 10,018 indexed comparisons. This release
contains the December 23 standalone proof by matching angles. Its manuscript
and checker total 92,094 bytes, down from 973,234 bytes for the earlier
proof and checker, a factor of 10.6. Both counts exclude numerical inputs.
The new checker covers 8,239 cases with 24,578 ordinary strips and a
separate argument through equality. The compressed trials occupy about
390 MiB.

## License

[MIT](LICENSE)
