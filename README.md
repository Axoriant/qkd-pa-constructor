# QKD PA Constructor — interactive command-line prototype

This repository provides a **menu-driven C++17 constructor** of cellular-automaton-based privacy-amplification recipes. It reuses the `qkd_core` library from [qkd-privacy-amplification](https://github.com/Axoriant/qkd-privacy-amplification); it does not duplicate the core transformations.

**Implemented:** choose frame size, compression rate, CA variant 113/123, initialization seed, number of rounds, order and multiplicity of Lambda/Pi/Theta, explicit Theta distance exponents, and SAC-like/BIC-like/BUC-like/timing diagnostics. Export output bytes for **external** NIST STS. One Gamma compression runs at the very end. The Theta stage counter **does not reset between rounds**.

**Not implemented:** graphical drag-and-drop editing, automatic discovery of cryptographically secure recipes, built-in NIST STS execution, or arbitrary new user-defined primitive plugins. Toeplitz is available in the base project as a standalone method, not as a composable CA primitive.

## Windows / Visual Studio 2022 (Release x64)

Keep both repositories side by side:

```text
C:\workspace\
  qkd-privacy-amplification\
  qkd-pa-constructor\
```

Run these commands in **Developer PowerShell for VS 2022** from any directory:

```powershell
cmake -S C:\workspace\qkd-pa-constructor -B C:\workspace\qkd-pa-constructor\build -G "Visual Studio 17 2022" -A x64
cmake --build C:\workspace\qkd-pa-constructor\build --config Release
ctest --test-dir C:\workspace\qkd-pa-constructor\build -C Release --output-on-failure
& "C:\workspace\qkd-pa-constructor\build\Release\qkd_pa_constructor.exe"
```

**With no command-line arguments, the interactive menu opens.** The menu offers:

1. Frame size, variant, rate, round count and initialization seed
2. Primitive sequence/order, e.g. `lambda,theta:3,pi,theta:2`
3. Enable/disable SAC, BIC, BUC and timing (set a trial count to `0` to skip)
4. Change the per-stage Theta distance exponents (or `AUTO`)
5. Show current configuration
6. Run selected diagnostics
7. Export a stream for **external** NIST STS
8. Help
0. Exit

In a recipe, `theta:3` is **three consecutive individual Theta stages**, not three rounds. The entire one-round recipe repeats `T` times. `lambda` and `pi` each apply once per mention; `gamma` is automatic and may not be placed inside a round. `N` must equal `40 * 2^k` with `k >= 1`. Output rate is implemented by selecting `round(rate * 40)` output columns; the achieved rate is therefore discretized.

### Example without the menu

```powershell
& "C:\workspace\qkd-pa-constructor\build\Release\qkd_pa_constructor.exe" --n 40960 --rate 0.125 --variant 113 --T 3 --sequence lambda,theta:2,pi,theta:3 --sac 500 --bic 400 --buc 400 --reps 10
```

**Select only SAC and timing:**

```powershell
& "C:\workspace\qkd-pa-constructor\build\Release\qkd_pa_constructor.exe" --n 1280 --T 2 --sequence lambda,theta,pi,theta --sac 500 --bic 0 --buc 0 --reps 10
```

**Custom Theta distances:** `--T 1 --sequence lambda,pi,theta:3 --distance-exponents 0,4,2` (for `N=1280`, distance exponents allowed are 0..4). The number of distance exponents must equal **total Theta calls across all rounds**. When omitted, exponents run `stage % ceil(log2(N / 40))` globally.

**Export only to external NIST STS (still prints a timing result):**

```powershell
& "C:\workspace\qkd-pa-constructor\build\Release\qkd_pa_constructor.exe" --n 1280 --T 1 --sequence lambda,pi,theta:6 --sac 0 --bic 0 --buc 0 --reps 1 --export-nist output.bin --sequences 100
```

## Scientific limitations

The built-in diagnostics estimate *average changed output bit percentage*, *correlations between shifted output-difference vectors*, and *byte-frequency chi-square/255*. These are **not strict SAC/BIC proofs**, not the complete NIST STS suite, and not evidence of a universally hash family or quantum key distribution security. A near-50% average does not by itself establish strict SAC. Timings cover transformation calls only, not all input generation or precomputation. Toeplitz, currently stored explicitly in the base module, is not suitable for very large frames without optimizing its implementation.
