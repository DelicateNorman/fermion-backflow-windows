# Two fermions and many backflow windows

Can two identical spin-polarized fermions exceed 1.709 times the one-particle optimum for cumulative backflow in the limit of many shared time windows? All momenta are positive and the motion is free on the line. The observable is the expected number of particles to the left of the origin.

Read [the question and partial results](proof.pdf) or [the source](proof.tex). Sections 2–9 give our proposed reduction to an optimization on the circle. Sections 10–12 explain the certificate and why nonuniform schedules help. The appendix refines a one-particle estimate independently of the target inequality. The analytic arguments are submitted for review.

![Uniform and perturbed observation densities with illustrative windows](windows.png)

## Try a counterexample

Run `python3 witness.py short.json` with the standard library. The same command accepts a path to your own JSON file. Use exactly two keys.

* `modes` holds a list of two linearly independent polynomials F and G.
* `weight` holds one nonzero polynomial Q. The normalized weight is the squared modulus of Q divided by the circle L² norm of Q².

A polynomial is a nonempty array of coefficients starting at degree zero. Each coefficient is a pair of signed integers giving the real and imaginary parts. Use [0,0] for a missing power. No degree or parity constraint enters the mathematical test. Large degrees and coefficients may exhaust computing resources or require adjustment of Python's integer string conversion limit for trusted data.

The [small example](short.json) uses F = 101 + 6z², G = 303z + 50z³ and Q = 10 + z². It exceeds the uniform-angle value. The [larger example](sample.json) scores between 1.708864645429 and 1.708864645430. Both print `no strict improvement certified` at 1.709. Only `strict improvement` indicates a counterexample under the reduction. Equality fails this strict test. Invalid data raise an exception. The comparison uses rational arithmetic throughout and the second output line brackets the score. A finite search without a winner cannot prove the proposed inequality.

## Reproduce the checks

In a fresh virtual environment with Python 3.12, run

```sh
python3 -m pip install python-flint==0.9.0
sh run.sh
```

See [expected output](check_output.txt) and [verification notes](audit.md). Keep assertions enabled. Last printed digits of the ball enclosures can depend on the build.

Optional experiments used NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2. From the repository root run

```sh
export OPENBLAS_NUM_THREADS=1
python3 design.py 80 > candidate.json
python3 witness.py candidate.json
python3 probe.py
MPLBACKEND=Agg python3 figure.py
latexmk -pdf proof.tex
```

The search may give slightly different coefficients across platforms. The figure uses the archived sample. Rebuilding the paper uses TeX Live including newtx and the figure. See [development history](log.md) and [selected technical excerpts](actions.jsonl).

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivation, programming, verification, graphics and writing.

Original text, illustrations and data are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
