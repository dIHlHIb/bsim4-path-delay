# First-passage bounds for BSIM4 logic paths

**How much can small, independent gate voltage shifts change the delay of a chain of logic gates?** For chains of 16 and 32 transistor-level stages, this package gives lower and upper delay bounds that hold for every combination of shifts up to 10 mV or 30 mV per transistor. A checker verifies all eight cases. Two settings per case give a lower bound on spread for the comparison differential inclusion. Across the eight experiments the largest certified upper bound on enclosure width divided by attainable spread for that inclusion is **2.9680**. Existence through every switch of the literal device law remains open.

[Paper](paper.pdf) · [Equation audit](MODEL.md) · [Coefficients](PARAMETERS.md) · [Proof details](PROOF.md) · [Checker](check.cpp)

## What is proved

The input rises from 0 to 1 V in 10 ps. Delay is the first final-output passage to or above 0.5 V measured from the input midpoint. Every transistor has its own physical gate voltage shift, fixed throughout the DC solve and transient. Each shift belongs to [−W,W]. Each output and internal stack node has a 1 fF shunt. In the mixed path the final two stages are a sensitized NAND2 and NOR2. Each has ten parallel rail units and an isolated body tied to the moving source of the path-controlled stack transistor. That gives 2N+22 independent offsets, versus 2N for the inverter chain.

The comparison differential inclusion has solutions from local DC starts and all its first passages are bounded. The bounds also cover every continuing local literal trajectory with absolutely continuous total charge. **Existence through every switch of the literal discontinuous device law remains open.** The lower bound on spread concerns the inclusion. These are conditional numerical interval proofs for one [45 nm HP](https://mec.umn.edu/ptm/) specialization. They concern the BSIM4 equations exactly as listed in [device.h](device.h) and [MODEL.md](MODEL.md), with the switches chosen there. They do not cover every BSIM4 option, the unmodified PTM card or silicon, and they give no general simulator error bound.

## Results in ps

F sets every gate to +W on odd stages and −W on even ones. S reverses the pattern. The two ratios divide the enclosure width by the indicated spread. Only the first ratio is a certified upper bound. The last two columns use independent numerical estimates.

|Path|N|W (mV)|Delay interval|F ≤|S ≥|Spread ≥|Width/spread ≤|Sample span|Width/span|
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|Inverter|16|10|76.14433–83.74802|78.83145|81.45963|2.62819|2.8932|3.90354|1.9479|
|Inverter|16|30|65.16890–93.12218|75.16939|85.64287|10.47348|2.6690|11.74644|2.3797|
|Inverter|32|10|154.05909–169.58140|159.56866|164.89960|5.33095|2.9118|7.94911|1.9527|
|Inverter|32|30|131.66719–188.67304|152.12661|173.43690|21.31030|2.6751|23.92074|2.3831|
|Mixed|16|10|77.51948–85.97546|80.34223|83.63526|3.29304|2.5679|3.98073|2.1242|
|Mixed|16|30|65.50941–96.29640|77.02027|87.39331|10.37304|2.9680|11.97860|2.5702|
|Mixed|32|10|155.43980–171.80479|160.70961|167.52108|6.81148|2.4026|8.02628|2.0389|
|Mixed|32|30|131.99107–191.85918|153.97673|175.18662|21.20990|2.8227|24.15290|2.4787|

Each proof entry rounds separately outwards from binary64 endpoints. The spread uses the lower bound at S minus the upper bound at F. Width/spread uses exact rational arithmetic on the original binary64 endpoints. Width/span uses floating-point arithmetic and the simulated span. F and S need not be extrema. The tighter mixed 10 mV witness bounds use the half-size grid. Every full box uses the standard grid.

## Conditional Lean proof

From this directory, with Lean 4.19.0 and Std, run

```sh
sh check-lean.sh
```

[Delay.eight_cases](lean/Main.lean) proves the eight first-passage
enclosures and the factor 2.9680 under explicit analytic and local clock
hypotheses. The kernel checks DC face signs, the clock sums, potential correction and
intersection, five-ps trigger adjustment, existence of the first hit given
the trace hypotheses, and the spread bound from two attainable witnesses.
It uses exact ticks for all archived endpoints. Passage times may be arbitrary
points on the ordered time axis.

The model takes the comparison solution relation as a parameter. DC existence follows
conditionally from the face enclosures, continuity and the external
Poincaré–Miranda theorem. Inclusion continuation, the numerical device replay
and its implication for the clock and face bounds remain outside Lean. See the [proof scope and
assumptions](lean/README.md). To rerun the C++ checks on all 28 input files
and compare their emitted clock data before checking the Lean proof, run
`sh check-lean.sh --replay` with the dependencies below.

## Reproduce locally

Use Python 3.9+, a C++17 compiler with POSIX headers, and little-endian IEEE binary64 as specified in the paper. On the tested arm64 Mac, from this directory run

```sh
python3 -B reproduce.py
```

The command builds in a temporary directory, verifies the deck declarations and rational estimates, rebuilds both global grids, checks the 24 ordinary and four refined certificates, exercises 18 refusal tests, checks 676 leakage intervals and 3,600 random affine evaluations, and simulates 16 vectors per case. The simulator uses separate device formulas. Proof results never depend on the sampled values. No download, external model file, service or proposal cache is required.

With ngspice 47 installed, run the following for the full experiment including four-terminal DC, AC, a leakage mutation and 40 direct path transients.

```sh
python3 -B reproduce.py --spice
```

The terminal test covers 240 grid biases, 80 independent seeded draws and 16 separate field-stress cases. For a detailed paired listing run `python3 -B terminals.py --rows`. The 40 path comparisons include 24 interior draws and 16 fixed vectors. With a 20 fs maximum step the largest observed absolute difference from the independent RK4 calculation was below 0.191 fs. Agreement at sampled points is a diagnostic.

Set `CXX` to select a compiler. `DELAY_STOP_FILE` names an optional stop flag and `DELAY_DUTY` in (0,1) adds pacing sleeps. The Python guard checks the stop file and a 4.85 GB free-space reserve on the working volume. At checkpoints the guarded C++ programs also check elapsed time since their first guard call (1,100 s limit) and peak resident memory (about 380 MB). The guards exit with status 75. During refusal tests the driver can report a child guard stop as an error with status 1. Subprocess timeouts are separate and can also end the run. The full run took about two minutes on an arm64 Mac. An interrupted check gives no result for the unfinished case.

## Certificate format and review

A file starts with an ASCII line containing type, N, W in mV, time steps per ps and phase subdivisions. INV or MIX denotes the topology. A suffix F or S fixes the vector. Subsequent little-endian double pairs contain lower and upper controls in the order described on page 6. The checker validates the faces and the clock before reporting a delay. Headers, endpoint order, truncation and end of file are checked. The replay driver also enforces the expected type and discretization for every file.

By dIHlHIb. AI systems wrote these programs, proofs and text. This package has had no human or journal review. [MIT for original programs and certificate data, CC BY 4.0 for exposition](LICENSE). Third-party models, publications and tools retain their own terms.
